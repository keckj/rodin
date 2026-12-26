/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_RECONSTRUCTION_H
#define RODIN_FREESURFACE_RECONSTRUCTION_H

#include <span>
#include <boost/geometry.hpp>
#include <boost/geometry/geometries/box.hpp>
#include <boost/geometry/geometries/point.hpp>
#include <boost/geometry/index/rtree.hpp>
#include <Eigen/Cholesky>
#include <Eigen/SparseCholesky>
#include <Rodin/Geometry/MinSTCut.h>
#include <Rodin/Distance/Eikonal.h>
#include <Rodin/Location/AABB.h>

#include "Flow.h"

namespace FreeSurface
{
  using namespace Geometry;
  using namespace Variational;
  using Math::SpatialPoint;

  /// One fixed connectivity, with the velocity space borrowing the mesh.
  struct State
  {
    MMG::Mesh mesh;
    VectorP1<Mesh<Context::Local>> space{mesh, mesh.getSpaceDimension()};
    MMG::VectorGridFunction velocity{space};
    size_t patchCells = 0;
    Real scale = 0;
  };

  /// @returns Minimum scaled and signed Jacobians on @p mesh, collecting defects in @p bad.
  inline Pair<Real, Real> quality(
    const MMG::Mesh& mesh, std::vector<SpatialPoint>* bad = nullptr)
  {
    constexpr Real qualityFloor = 0.30;
    Real minimum = 1, determinant = std::numeric_limits<Real>::max();
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      const Point center(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
      const auto& J = center.getJacobian();
      const Real det = J.determinant();
      if (!(det > 0))
        Alert::Exception() << "Inverted mesh." << Alert::Raise;
      determinant = std::min(det, determinant);
      const Real q = 2 * det / J.squaredNorm();
      if (bad && q < qualityFloor)
        bad->push_back(center.getPhysicalCoordinates());
      minimum = std::min(minimum, q);
    }
    return {minimum, determinant};
  }

  struct Balance
  {
    SpatialPoint momentum{0, 0};
    Real kinetic = 0, potential = 0, length = 0, center = 0, rise = 0, flux = 0;
  };

  struct Normal
  {
    SpatialPoint integral{0, 0};
    Real length = 0, weight = 1;
  };

  /// @returns Integrals of the water normal and the scalar hats on the interface of @p mesh.
  inline IndexMap<Normal> normals(const MMG::Mesh& mesh)
  {
    FaceNormal normal(mesh);
    normal.traceOf(Water);
    IndexMap<Normal> g;
    for (auto face = mesh.getFace(); face; ++face)
    {
      if (face->getAttribute() != Interface)
        continue;
      const Point x(*face, Polytope::Traits(face->getGeometry()).getCentroid());
      const Real l = face->getMeasure() / 2;
      const SpatialPoint n = l * normal(x);
      for (Index i : face->getVertices())
      {
        g[i].integral += n;
        g[i].length += l;
      }
    }
    return g;
  }

  /// Restore @p area on @p mesh, extending the normal motion over @p radius at contact.
  inline bool restore(
    MMG::Mesh& mesh, Real area, Real radius = 0, std::span<const SpatialPoint> film = {})
  {
    constexpr Real tolerance = 1.e-13; // Square metres on the unit box.
    constexpr size_t iterations = 32; // Allow strain-limited substeps at a merger.
    for (size_t j = 0; j < iterations; ++j)
    {
      const Real da = area - mesh.getArea(Water);
      if (std::abs(da) < tolerance)
        return true;
      auto g = normals(mesh);
      for (Index i : mesh.getRequiredVertices())
        g.erase(i);
      for (auto& [i, v] : g)
      {
        const auto p = mesh.getVertexCoordinates(i);
        Real r = 1;
        for (const auto& x : film)
          r = std::min(r, 9 * (p - x).squaredNorm() / (radius * radius));
        v.weight = film.empty() ? 1 : (1 - r) * (1 - r);
      }
      VectorP1<Mesh<Context::Local>> space(mesh, 2);
      MMG::VectorGridFunction move(space);
      for (Index i = 0; i < mesh.getVertexCount(); ++i)
      {
        if (mesh.getRequiredVertices().count(i) || (!radius && !g.count(i)))
          continue;
        SpatialPoint w{0, 0};
        if (radius)
        {
          // Wendland C2 kernel, also moving interior vertices near a closing film.
          const auto x = mesh.getVertexCoordinates(i);
          for (const auto& [j, v] : g)
          {
            const Real r = (x - mesh.getVertexCoordinates(j)).norm() / radius;
            if (r < 1)
              w += std::pow(1 - r, 4) * (1 + 4 * r) * v.weight * v.integral;
          }
        }
        else
          w = g.at(i).integral / g.at(i).length;
        for (Index k = 0; k < 2; ++k)
          move[space.getDOFs(0, i)[k]] = w[k];
      }
      for (auto face = mesh.getBoundary(); face; ++face)
      {
        const auto tag = face->getAttribute().value();
        if (tag != Wall && tag != Wall + 1)
          continue;
        for (Index i : face->getVertices())
          move[space.getDOFs(0, i)[tag - Wall]] = 0;
      }
      Real derivative = 0;
      for (const auto& [i, v] : g)
      {
        for (Index k = 0; k < 2; ++k)
          derivative += v.integral[k] * move[space.getDOFs(0, i)[k]];
      }
      if (!(derivative > 0))
        break;
      move.getData() *= da / derivative;
      mesh.displace(strainLimit(mesh, Jacobian(move), 1) * move);
    }
    return false;
  }

  /// @brief Local reconstruction of two fitted fluids with a fixed exterior trace.
  struct Reconstruction
  {
    Flow flow;
    Real h, contact;
    SpatialPoint forcedCentre = {0.5, 0.5};

    /// @returns Integrated fluid diagnostics for @p state.
    Balance measure(const State& state) const
    {
      Balance b;
      for (auto cell = state.mesh.getCell(); cell; ++cell)
      {
        const auto material = cell->getAttribute().value();
        if (material != Air && material != Water)
          continue;
        const Real rho = flow.fluid(material).density;
        const auto& rule = QF::QuadratureFormula::get(2, cell->getGeometry());
        const auto& points = cell->getQuadrature(rule);
        for (size_t j = 0; j < points.getSize(); ++j)
        {
          const auto& x = points.getPoint(j);
          const auto value = state.velocity(x);
          const Real w = rule.getWeight(j) * x.getDistortion();
          if (material == Air)
          {
            b.center += w * x.y();
            if (rho > 0)
              b.rise += w * value.y();
          }
          b.potential += w * rho * flow.gravity * x.y();
          b.kinetic += w * rho * value.squaredNorm() / 2;
          b.momentum += (w * rho) * value;
        }
      }
      b.length = state.mesh.getMeasure(1, Interface);
      for (const auto& [i, g] : normals(state.mesh))
      {
        for (Index k = 0; k < 2; ++k)
          b.flux += g.integral[k] * state.velocity[state.space.getDOFs(0, i)[k]];
      }
      return b;
    }

    /// @param mesh Triangulation whose walls and material faces are to be labelled.
    static void prepare(MMG::Mesh& mesh)
    {
      auto& incidence = mesh.getConnectivity();
      incidence.compute(1, 2).compute(2, 1).compute(0, 2).compute(0, 0).compute(2, 2);
      for (auto face = mesh.getFace(); face; ++face)
      {
        if (face->getAttribute() == Interface || face->getAttribute() == 0)
          mesh.setAttribute(face.key(), {});
      }
      mesh.trace({{{Water, Air}, Interface}});
      // Discard transient MMG constraints and rebuild the material constraints.
      mesh.getRequiredVertices().clear();
      mesh.getRequiredEdges().clear();
      mesh.getRidges().clear();
      mesh.getRequiredTriangles().clear();
      // Nonfluid cells are Lagrangian. MMG2D exports only tagged edges.
      for (auto cell = mesh.getCell(); cell; ++cell)
      {
        if (cell->getAttribute() == Water || cell->getAttribute() == Air)
          continue;
        mesh.setRequiredTriangle(cell->getIndex());
        for (Index i : cell->getVertices())
          mesh.setRequiredVertex(i);
        for (Index j : incidence.getIncidence({2, 1}, cell->getIndex()))
        {
          const auto& star = incidence.getIncidence({1, 2}, j);
          if (star.size() == 2 &&
            mesh.getAttribute(2, star[0]) == mesh.getAttribute(2, star[1]))
            continue;
          if (!mesh.getAttribute(1, j))
            mesh.setAttribute({1, j}, Wall + mesh.getSpaceDimension());
          mesh.setRequiredEdge(j);
        }
      }
      IndexMap<size_t> axes;
      mesh.getCorners().clear();
      for (auto face = mesh.getBoundary(); face; ++face)
      {
        const auto& edge = face->getVertices();
        const auto tangent =
          mesh.getVertexCoordinates(edge[1]) - mesh.getVertexCoordinates(edge[0]);
        const size_t axis = std::abs(tangent.x()) > std::abs(tangent.y());
        mesh.setAttribute(face.key(), Wall + axis);
        for (Index i : edge)
        {
          if (axes.try_emplace(i, axis).first->second != axis)
            mesh.getCorners().insert(i);
        }
      }
      if (mesh.getCorners().size() != 4)
        Alert::Exception() << "Expected four box corners." << Alert::Raise;
    }

    /// Keep the fitted contour of @p mesh exactly during adaptation.
    static void pinInterface(MMG::Mesh& mesh)
    {
      for (auto edge = mesh.getFace(); edge; ++edge)
      {
        if (edge->getAttribute() != Interface)
          continue;
        mesh.setRequiredEdge(edge->getIndex());
        for (Index i : edge->getVertices())
          mesh.setRequiredVertex(i);
      }
    }

    /// Apply MMG size and curvature control on @p mesh, halving the size for a @p forced test.
    void adapt(MMG::Mesh& mesh, bool forced = false) const
    {
      P1 space(mesh);
      MMG::RealGridFunction size(space);
      Distance::Eikonal(size).setInterior(Water).setInterface(Interface).solve();
      constexpr Real coarse = 3; // Interior edge ceiling in units of h.
      for (Index i = 0; i < mesh.getVertexCount(); ++i)
        size[i] = forced ? h / 2 : std::min(coarse * h, h + std::abs(size[i]) / 2);
      MMG::Adapt()
        .setHMin(h / 4)
        .setHMax(coarse * h)
        .setHausdorff(h / 40)
        .setAngleDetection(false)
        .adapt(mesh, size);
    }

    /// @returns Switched cells of @p mesh. Append interface size defects to @p bad.
    IndexVector contacts(const MMG::Mesh& mesh, std::vector<SpatialPoint>& bad) const
    {
      bool unresolved = false;
      for (auto face = mesh.getFace(); face; ++face)
      {
        if (face->getAttribute() == Interface &&
          (face->getMeasure() > 2 * h || face->getMeasure() < h / 8))
        {
          const Point x(*face, Polytope::Traits(face->getGeometry()).getCentroid());
          bad.push_back(x.getPhysicalCoordinates());
          unresolved |= face->getMeasure() < h / 8;
        }
      }
      // Two long interfaces cost as much as changing a strip of width contact.
      MinSTCut<Mesh<Context::Local>> cut(mesh);
      auto p = cut.getParameters();
      p.fidelity = 2 / contact;
      p.smoothing = [&](const Polytope& face) -> Real {
        return mesh.getRequiredEdges().count(face.getIndex()) ? 0 : 1;
      };
      auto labels = cut.setParameters(p).classify(
        [](const Polytope& t) -> Real { return t.getAttribute() == Water ? -1 : 1; });
      IndexVector changed;
      std::ranges::copy_if(labels.inside, std::back_inserter(changed),
        [&](Index i) { return mesh.getAttribute(2, i) == Air; });
      std::ranges::copy_if(labels.outside, std::back_inserter(changed),
        [&](Index i) { return mesh.getAttribute(2, i) == Water; });
      // Accept a change of connectivity or a film next to a slip wall.
      if (changed.empty() || unresolved)
        return changed;
      auto same = [](const auto& a, const auto& b) {
        return a.getAttribute() == b.getAttribute();
      };
      auto trial = mesh;
      for (Index i : changed)
        trial.setAttribute({2, i}, mesh.getAttribute(2, i) == Water ? Air : Water);
      if (mesh.ccl(same).getComponents().size() ==
        trial.ccl(same).getComponents().size())
      {
        auto interior = [&](Index j) {
          const Real x = mesh.getVertexCoordinates(j).x();
          return std::ranges::all_of(mesh.getCorners(), [&](Index i) {
            return std::abs(x - mesh.getVertexCoordinates(i).x()) >= contact;
          });
        };
        std::erase_if(changed, [&](Index i) {
          return std::ranges::all_of(mesh.getCell(i)->getVertices(), interior);
        });
      }
      return changed;
    }

    /// Repair @p bad cells and switch @p close labels, enlarging the patch if infeasible.
    std::unique_ptr<State> remesh(const State& old, const Balance& previous,
      const IndexVector& close, const std::vector<SpatialPoint>& bad = {},
      Real extra = 0) const
    {
      const bool force = close.empty() && bad.empty();
      auto patch = old.mesh;
      std::vector<SpatialPoint> centres = bad;
      for (Index i : close)
      {
        const auto cell = patch.getCell(i);
        const Point x(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
        centres.push_back(x.getPhysicalCoordinates());
        patch.setAttribute(cell.key(), cell->getAttribute() == Water ? Air : Water);
      }
      if (force)
        centres.push_back(forcedCentre);
      prepare(patch);
      constexpr Real radius = 6; // Two coarse edges beyond a defect.
      const Real size = close.empty() ? h : std::max(h, contact);
      const Real reach = ((force ? radius / 2 : radius) + extra) * size;
      auto active = [&](Index i) {
        const auto x = patch.getVertexCoordinates(i);
        return std::ranges::any_of(
          centres, [&](const auto& c) { return (x - c).norm() < reach; });
      };
      bool dry = flow.air.density == 0 && close.empty();
      for (auto cell = patch.getCell(); cell; ++cell)
      {
        if (std::ranges::none_of(cell->getVertices(), active))
        {
          patch.setRequiredTriangle(cell->getIndex());
          for (Index i : cell->getVertices())
            patch.setRequiredVertex(i);
        }
        else if (cell->getAttribute() == Water)
          dry = false;
      }
      if (force)
        pinInterface(patch);
      auto fitted = patch;
      adapt(fitted, force);
      auto rebuilt = rebuild(fitted);
      prepare(rebuilt);
      auto next = std::make_unique<State>(std::move(rebuilt));
      // On a dry patch every water cell and its trace are already pinned.
      next->patchCells = patch.getCellCount() - patch.getRequiredTriangles().size();
      next->scale = 1;
      for (const auto& [i, j] : pin(patch, next->mesh))
      {
        const auto& from = old.space.getDOFs(0, i);
        const auto& to = next->space.getDOFs(0, j);
        for (Index k = 0; k < 2; ++k)
          next->velocity[to[k]] = old.velocity[from[k]];
      }
      const Real width = close.empty() && !extra ? 0 : (3 + extra) * size;
      if (!restore(next->mesh, old.mesh.getArea(Water), width,
            std::span(centres).subspan(bad.size(), extra ? 0 : close.size())) ||
        (!dry && !project(old, patch, *next, previous)))
      {
        // Add one coarse edge of support for area or energy feasibility.
        if (extra >= 12)
          Alert::Exception() << "Infeasible reconstruction." << Alert::Raise;
        return remesh(old, previous, close, bad, extra + 3);
      }
      prepare(next->mesh);
      return next;
    }

    /// Project with a prescribed trace. Return false for an infeasible budget.
    bool project(const State& old, const MMG::Mesh& patch, State& next,
      const Balance& target) const
    {
      const auto& mesh = next.mesh;
      const bool transfer = &old != &next;
      IndexSet fixed;
      for (auto face = mesh.getBoundary(); face; ++face)
      {
        const auto tag = face->getAttribute().value();
        if (tag == Skin || tag == Contact || tag == Outlet)
          continue;
        const size_t axis = tag - Wall;
        for (Index i : face->getVertices())
        {
          const auto& dofs = next.space.getDOFs(0, i);
          fixed.insert(dofs[axis]);
          if (flow.noSlipLids && axis == 1)
            fixed.insert(dofs[0]);
        }
      }
      // Embed the free coefficients with R. The remainder is the prescribed trace.
      using Sparse = Math::SparseMatrix<Real>;
      const auto& V = next.space;
      const size_t n = V.getSize();
      std::vector<Math::SparseTriplet<Real>> entries;
      for (Index i = 0; i < mesh.getVertexCount(); ++i)
      {
        if (mesh.getRequiredVertices().count(i) ||
          (flow.air.density == 0 && !Flow::supports(mesh, i, Water)))
          continue;
        for (Index j : V.getDOFs(0, i))
        {
          if (!fixed.count(j))
            entries.emplace_back(j, entries.size(), 1);
        }
      }
      if (entries.empty())
        return false;
      Sparse R(n, entries.size());
      R.setFromTriplets(entries.begin(), entries.end());
      TrialFunction u(V);
      TestFunction v(V);
      BilinearForm mass(u, v);
      mass = Integral(flow.water.density * u, v).over(Water) +
        Integral(flow.air.density * u, v).over(Air);
      mass.assemble();
      const auto& M = mass.getOperator();
      const Sparse A = R.transpose() * M * R;
      Eigen::SimplicialLDLT<Sparse> solver(A);
      if (solver.info() != Eigen::Success)
        Alert::Exception() << "Singular patch mass." << Alert::Raise;

      // Boundary lift, cross mass, two translations and water flux.
      Math::RealMatrix rhs = Math::RealMatrix::Zero(n, 5);
      auto& data = next.velocity.getData();
      if (transfer)
      {
        namespace bg = boost::geometry;
        namespace bgi = bg::index;
        using Corner = bg::model::point<Real, 2, bg::cs::cartesian>;
        using Box = bg::model::box<Corner>;
        using Entry = std::pair<Box, Index>;
        const auto box = [](const MMG::Mesh& grid, const Polytope& cell) {
          auto lo = grid.getVertexCoordinates(cell.getVertices()[0]), hi = lo;
          for (Index i : cell.getVertices())
          {
            const auto x = grid.getVertexCoordinates(i);
            for (Index j = 0; j < 2; ++j)
            {
              lo[j] = std::min(lo[j], x[j]);
              hi[j] = std::max(hi[j], x[j]);
            }
          }
          return Box(Corner(lo.x(), lo.y()), Corner(hi.x(), hi.y()));
        };
        std::vector<Entry> source;
        for (auto cell = patch.getCell(); cell; ++cell)
        {
          const Index i = cell->getIndex();
          if (!patch.getRequiredTriangles().count(i) && cell->getAttribute() != Solid)
            source.emplace_back(box(patch, *cell), i);
        }
        const bgi::rtree<Entry, bgi::quadratic<16>> tree(source.begin(), source.end());
        IndexVector cells;
        for (auto cell = mesh.getCell(); cell; ++cell)
        {
          if (cell->getAttribute() == Solid ||
            mesh.getRequiredTriangles().count(cell->getIndex()))
            continue;
          const Real rho = flow.fluid(*cell->getAttribute()).density;
          if (rho == 0)
            continue;
          cells.clear();
          for (auto it = tree.qbegin(bgi::intersects(box(mesh, *cell))); it != tree.qend(); ++it)
            cells.push_back(it->second);
          std::ranges::sort(cells);
          const auto load = moments(old, cells, *cell);
          for (Index i = 0; i < 3; ++i)
          {
            const auto& d = V.getDOFs(0, cell->getVertices()[i]);
            rhs(d[0], 1) += rho * load(i, 0);
            rhs(d[1], 1) += rho * load(i, 1);
          }
        }
        for (const auto& [i, g] : normals(mesh))
        {
          for (Index k = 0; k < 2; ++k)
            rhs(V.getDOFs(0, i)[k], 4) = g.integral[k];
        }
      }
      else
        rhs.col(1) = M * data;
      for (const auto& e : entries)
        data[e.row()] = 0;
      const auto boundary = measure(next);
      rhs.col(0) = -M * data;
      const Math::Vector<Real> weights = M * Math::Vector<Real>::Ones(n);
      for (Index i = 0; i < mesh.getVertexCount(); ++i)
      {
        const auto& d = V.getDOFs(0, i);
        rhs(d[0], 2) = weights[d[0]];
        rhs(d[1], 3) = weights[d[1]];
      }
      const Math::RealMatrix B = R.transpose() * rhs;
      const Math::RealMatrix z = solver.solve(B);
      // Mass-orthogonal projection onto the affine constraint space.
      const Index count = B.col(4).isZero(0) ? 2 : 3;
      if (transfer && count == 2 && std::abs(target.flux - boundary.flux) > 1.e-10)
        return false;
      const auto C = B.middleCols(2, count), lifts = z.middleCols(2, count);
      Eigen::LDLT<Eigen::MatrixXd> factor(C.transpose() * lifts);
      if (!factor.isPositive() || factor.vectorD().minCoeff() <= 0)
        return false;
      Math::Vector<Real> b(3);
      for (Index k = 0; k < 2; ++k)
        b[k] = target.momentum[k] - boundary.momentum[k];
      b[2] = target.flux - boundary.flux;
      const Math::Vector<Real> base =
        z.col(0) + lifts * factor.solve(b.head(count) - C.transpose() * z.col(0));
      const Math::Vector<Real> delta =
        z.col(1) - lifts * factor.solve(C.transpose() * z.col(1));
      for (const auto& e : entries)
        data[e.row()] = base[e.col()];
      const Real low = measure(next).kinetic;
      const Real gain = boundary.potential - target.potential +
        flow.tension * (boundary.length - target.length);
      const Real limit = target.kinetic - std::max(0., gain);
      const Real high = delta.dot(A * delta) / 2;
      constexpr Real roundoff = 1.e-11; // Absolute energy allowance in J/m.
      if (low > limit + roundoff)
        return false;
      const Real scale =
        high > 0 ? std::sqrt(std::clamp((limit - low) / high, 0., 1.)) : 1;
      for (const auto& e : entries)
        data[e.row()] += scale * delta[e.col()];
      next.scale = scale;
      return true;
    }

    /// @returns Triangles from @p fitted without duplicate MMG edges on required cells.
    static MMG::Mesh rebuild(const MMG::Mesh& fitted)
    {
      auto builder = Mesh<Context::Local>::Build();
      builder.initialize(2).setVertices(fitted.getVertices());
      for (auto cell = fitted.getCell(); cell; ++cell)
      {
        const auto v = cell->getVertices();
        builder.polytope(cell->getGeometry(), {v[0], v[1], v[2]})
          .attribute(cell.key(), cell->getAttribute());
      }
      return builder.finalize();
    }

    /// @returns Image of the required vertices of @p old on the rebuilt mesh @p next.
    static IndexMap<Index> pin(const MMG::Mesh& old, MMG::Mesh& next)
    {
      Location::AABB locator(next);
      IndexMap<Index> image;
      for (Index i : old.getRequiredVertices())
      {
        const auto point = locator.locate(0, old.getVertexCoordinates(i));
        if (!point)
          Alert::Exception() << "MMG moved a required vertex." << Alert::Raise;
        image[i] = point->getPolytope().getIndex();
      }
      for (const auto& [i, j] : image)
      {
        next.setRequiredVertex(j);
        const auto x = old.getVertexCoordinates(i);
        if ((x - next.getVertexCoordinates(j)).norm() != 0)
          next.setVertexCoordinates(j, x);
      }
      for (size_t d : {1, 2})
      {
        for (Index i : d == 1 ? old.getRequiredEdges() : old.getRequiredTriangles())
        {
          auto key = old.getPolytope(d, i)->getVertices();
          for (auto& j : key)
            j = image.at(j);
          const auto k = next.getConnectivity().getIndex(d, key);
          if (!k || (d == 2 && next.getAttribute(d, *k) != old.getAttribute(d, i)))
            Alert::Exception() << "MMG cut a required entity." << Alert::Raise;
          if (d == 1)
          {
            next.setAttribute({1, *k}, old.getAttribute(d, i));
            next.setRequiredEdge(*k);
          }
          else
            next.setRequiredTriangle(*k);
        }
      }
      return image;
    }

    private:
      /// @returns Integrals of @p old on @p cells against the three hats of @p cell.
      template <class Scalar = Real>
      static Math::SpatialMatrix<Real> moments(
        const State& old, const IndexVector& cells, const Polytope& cell)
      {
        const Point x(cell, Polytope::Traits(cell.getGeometry()).getVertex(0));
        const auto& inverse = x.getJacobianInverse();
        Math::SpatialMatrix<Real> load(3, 2);
        load.setZero();
        // Clip in the reference triangle. Barycentric coordinates and
        // old velocity are affine on every piece of the intersection.
        struct Sample
        {
          Math::SpatialVector<Scalar> hat;
          SpatialPoint u;
        };
        std::vector<Sample> polygon, cut;
        Scalar covered = 0;
        for (Index j : cells)
        {
          polygon.clear();
          const auto source = old.mesh.getCell(j);
          for (Index i : source->getVertices())
          {
            const SpatialPoint y =
              inverse * (old.mesh.getVertexCoordinates(i) - x.getPhysicalCoordinates());
            const auto& dofs = old.space.getDOFs(0, i);
            polygon.push_back({{Scalar(1) - y.x() - y.y(), y.x(), y.y()},
              {old.velocity[dofs[0]], old.velocity[dofs[1]]}});
          }
          for (Index k = 0; k < 3 && !polygon.empty(); ++k)
          {
            cut.clear();
            const auto* a = &polygon.back();
            for (const auto& b : polygon)
            {
              const Scalar p = a->hat[k], q = b.hat[k];
              if ((p < 0 && q > 0) || (p > 0 && q < 0))
              {
                const Scalar r = p / (p - q);
                cut.push_back(
                  {a->hat + r * (b.hat - a->hat), a->u + Real(r) * (b.u - a->u)});
              }
              if (q >= 0)
                cut.push_back(b);
              a = &b;
            }
            polygon.swap(cut);
          }
          for (Index k = 2; k < polygon.size(); ++k)
          {
            const auto& a = polygon[0];
            const auto& b = polygon[k - 1];
            const auto& c = polygon[k];
            const auto v = b.hat - a.hat, w = c.hat - a.hat;
            const Scalar fraction = v[1] * w[2] - v[2] * w[1];
            covered += fraction;
            // Degree two is exact at the three edge midpoints.
            const auto add = [&](const Sample& p, const Sample& q) {
              const auto h = p.hat + q.hat;
              const SpatialPoint sum{Real(h[0]), Real(h[1]), Real(h[2])};
              load += (Real(fraction) / 12) * Math::SpatialMatrix<Real>(sum) *
                (p.u + q.u).transpose();
            };
            add(a, b);
            add(b, c);
            add(c, a);
          }
        }
        constexpr Real coverageTolerance = 1.e-9; // Relative triangle area.
        if (std::abs(covered - 1) > coverageTolerance)
        {
          // Reclip slivers in extended precision before rejecting the transfer.
          if constexpr (std::is_same_v<Scalar, Real>)
            return moments<long double>(old, cells, cell);
          Alert::Exception() << "Patch coverage error " << Real(covered - 1) << Alert::Raise;
        }
        return cell.getMeasure() * load;
      }
  };
}
#endif
