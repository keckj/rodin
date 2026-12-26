/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_RECONSTRUCTION_H
#define RODIN_FREESURFACE_RECONSTRUCTION_H

#include <chrono>
#include <cstring>
#include <functional>
#include <span>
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
    Real adaptTime = 0, projectTime = 0, coverage = 0;
    size_t pinned = 0, switched = 0;
  };

  constexpr Real tetrahedronFloor = 0.12; // Mean ratio that triggers reconstruction.

  /// @returns Mean ratio for a tetrahedron with vertices @p v in @p x and signed Jacobian @p det.
  inline Real meanRatio(const PointCloud& x, const auto& v, Real det)
  {
    if (det <= 0)
      return 0;
    Real sum = 0;
    for (Index i = 1; i < 4; ++i)
    {
      for (Index j = 0; j < i; ++j)
        sum += (x[v[i]] - x[v[j]]).squaredNorm();
    }
    return 12 * std::pow(det / 2, 2. / 3) / sum;
  }

  /// @returns Minimum scaled and signed Jacobians on @p mesh, collecting defects in @p bad.
  inline Pair<Real, Real> quality(
    const MMG::Mesh& mesh, std::vector<SpatialPoint>* bad = nullptr)
  {
    const size_t d = mesh.getSpaceDimension();
    // In 3D use the permutation-invariant mean ratio, one for a regular tetrahedron.
    const Real qualityFloor = d == 2 ? 0.30 : tetrahedronFloor;
    Real minimum = 1, determinant = std::numeric_limits<Real>::max();
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      const Point center(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
      const auto& J = center.getJacobian();
      const Real det = J.determinant();
      if (!(det > 0))
        Alert::Exception() << "Inverted mesh." << Alert::Raise;
      determinant = std::min(det, determinant);
      const Real q = d == 2 ? 2 * det / J.squaredNorm()
                            : meanRatio(mesh.getVertices(), cell->getVertices(), det);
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

  /// @returns Step up to @p dt with the same strain bound as the ALE predictor.
  template <class Field>
  Real strainLimit(const MMG::Mesh& mesh, const Field& gradient, Real dt)
  {
    constexpr Real maxStrain = 0.4;
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      const Point x(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
      const Real strain = gradient(x).norm();
      if (dt * strain > maxStrain)
        dt = maxStrain / strain;
    }
    return dt;
  }

  struct Normal
  {
    SpatialPoint integral;
    Real length = 0, weight = 1;
  };

  /// @returns Integrals of the water normal and the scalar hats on the interface of @p mesh.
  inline IndexMap<Normal> normals(const MMG::Mesh& mesh)
  {
    const size_t d = mesh.getSpaceDimension();
    FaceNormal normal(mesh);
    normal.traceOf(Water);
    IndexMap<Normal> g;
    for (auto face = mesh.getFace(); face; ++face)
    {
      if (face->getAttribute() != Interface)
        continue;
      const Point x(*face, Polytope::Traits(face->getGeometry()).getCentroid());
      const Real l = face->getMeasure() / d;
      const SpatialPoint n = l * normal(x);
      for (Index i : face->getVertices())
      {
        auto& v = g.try_emplace(i, Normal{SpatialPoint::Zero(d)}).first->second;
        v.integral += n;
        v.length += l;
      }
    }
    return g;
  }

  /// Restore @p area on @p mesh, extending the normal motion over @p radius at contact.
  inline bool restore(
    MMG::Mesh& mesh, Real area, Real radius = 0, std::span<const SpatialPoint> film = {})
  {
    const size_t d = mesh.getSpaceDimension();
    constexpr Real tolerance = 1.e-13; // m^d on the unit box.
    constexpr size_t iterations = 32; // Allow strain-limited substeps at a merger.
    for (size_t j = 0; j < iterations; ++j)
    {
      const Real da = area - mesh.getMeasure(d, Water);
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
      VectorP1<Mesh<Context::Local>> space(mesh, d);
      MMG::VectorGridFunction move(space);
      for (Index i = 0; i < mesh.getVertexCount(); ++i)
      {
        if (mesh.getRequiredVertices().count(i) || (!radius && !g.count(i)))
          continue;
        auto w = SpatialPoint::Zero(d);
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
        for (Index k = 0; k < d; ++k)
          move[space.getDOFs(0, i)[k]] = w[k];
      }
      for (auto face = mesh.getBoundary(); face; ++face)
      {
        for (Index i : face->getVertices())
          move[space.getDOFs(0, i)[*face->getAttribute() - Wall]] = 0;
      }
      Real derivative = 0;
      for (const auto& [i, v] : g)
      {
        for (Index k = 0; k < d; ++k)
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
    // A case may capture a moving centre. The second argument is distance to
    // the fitted interface, zero when probing the proposed graph-cut length.
    std::function<Real(const SpatialPoint&, Real)> spacing;
    Real ceiling = 3 * h; // Default interior edge ceiling.

    /// @returns Target spacing at @p x, given unsigned interface @p distance.
    Real pitch(const SpatialPoint& x, Real distance = 0) const
    {
      const Real size = spacing ? spacing(x, distance) : h + distance / 2;
      return std::clamp(size, h, ceiling);
    }

    /// @returns The geometric fitting tolerance, also used to bound sliver repair.
    Real hausdorff() const
    {
      return h / 40;
    }

    /// @returns Integrated fluid diagnostics for @p state.
    Balance measure(const State& state) const
    {
      const size_t d = state.mesh.getSpaceDimension();
      Balance b{SpatialPoint::Zero(d)};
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
            b.center += w * x(d - 1);
            if (rho > 0)
              b.rise += w * value[d - 1];
          }
          b.potential += w * rho * flow.gravity * x(d - 1);
          b.kinetic += w * rho * value.squaredNorm() / 2;
          b.momentum += (w * rho) * value;
        }
      }
      b.length = state.mesh.getMeasure(d - 1, Interface);
      for (const auto& [i, g] : normals(state.mesh))
      {
        for (Index k = 0; k < d; ++k)
          b.flux += g.integral[k] * state.velocity[state.space.getDOFs(0, i)[k]];
      }
      return b;
    }

    /**
     * @brief Rebuild the boundary labels and MMG constraints from cell incidence.
     * @param mesh Fitted simplicial mesh.
     * @param trial Whether the proposed labels can still be rejected.
     * @returns False for a nonmanifold trial surface.
     */
    static bool prepare(MMG::Mesh& mesh, bool trial = false)
    {
      const size_t d = mesh.getSpaceDimension();
      auto& incidence = mesh.getConnectivity();
      incidence.compute(d - 1, d).compute(d, d - 1).compute(0, d).compute(0, 0).compute(d, d);
      if (d == 3)
        incidence.compute(1, 3).compute(2, 1).compute(1, 2);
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
      mesh.getRequiredTetrahedra().clear();
      // Nonfluid cells are Lagrangian. MMG2D exports only tagged edges.
      for (auto cell = mesh.getCell(); cell; ++cell)
      {
        if (cell->getAttribute() == Water || cell->getAttribute() == Air)
          continue;
        if (d != 2)
          Alert::Exception() << "Expected only water and void." << Alert::Raise;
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
        const auto x = mesh.getVertexCoordinates(edge[0]);
        size_t axis = 0;
        Real width = std::numeric_limits<Real>::max();
        for (size_t j = 0; j < d; ++j)
        {
          Real span = 0;
          for (Index i : edge)
            span = std::max(span, std::abs(mesh.getVertexCoordinates(i)[j] - x[j]));
          if (span < width)
          {
            width = span;
            axis = j;
          }
        }
        mesh.setAttribute(face.key(), Wall + axis);
        for (Index i : edge)
          axes[i] |= size_t(1) << axis;
      }
      for (const auto& [i, mask] : axes)
      {
        if (mask + 1 == (size_t(1) << d))
          mesh.getCorners().insert(i);
      }
      if (mesh.getCorners().size() != (size_t(1) << d))
        Alert::Exception() << "Invalid box corners " << mesh.getCorners().size() << Alert::Raise;
      if (d == 3)
      {
        if (!manifold(mesh, axes))
        {
          if (trial)
            return false;
          Alert::Exception() << "Nonmanifold water surface." << Alert::Raise;
        }
        // Keep only the box creases sharp. A high dihedral angle on a
        // moving free surface must not turn it into a geometric ridge.
        for (auto edge = mesh.getPolytope(1); edge; ++edge)
        {
          const auto& v = edge->getVertices();
          const auto a = axes.find(v[0]), b = axes.find(v[1]);
          const size_t common = a != axes.end() && b != axes.end()
            ? a->second & b->second : 0;
          const bool ridge = common && (common & (common - 1));
          if (ridge)
          {
            mesh.setAttribute(edge.key(), Wall);
            mesh.setRidge(edge->getIndex());
          }
          else if (edge->getAttribute())
            mesh.setAttribute(edge.key(), {});
        }
      }
      return true;
    }

    /// @returns Cells of @p mesh required to survive adaptation unchanged.
    static const IndexSet& required(const MMG::Mesh& mesh)
    {
      return mesh.getSpaceDimension() == 2 ? mesh.getRequiredTriangles()
                                           : mesh.getRequiredTetrahedra();
    }

    /// Protect cell @p i of @p mesh, including all its vertices.
    static void pinCell(MMG::Mesh& mesh, Index i)
    {
      if (mesh.getSpaceDimension() == 2)
        mesh.setRequiredTriangle(i);
      else
        mesh.setRequiredTetrahedron(i);
      for (Index j : mesh.getCell(i)->getVertices())
        mesh.setRequiredVertex(j);
    }

    /// Keep the fitted contour of @p mesh exactly during adaptation.
    static void pinInterface(MMG::Mesh& mesh)
    {
      for (auto edge = mesh.getFace(); edge; ++edge)
      {
        if (edge->getAttribute() != Interface)
          continue;
        if (mesh.getSpaceDimension() == 3)
        {
          // The MMG3D adapter exports only exterior triangles.
          for (Index i : mesh.getConnectivity().getIncidence({2, 3}, edge->getIndex()))
            pinCell(mesh, i);
          continue;
        }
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
      for (Index i = 0; i < mesh.getVertexCount(); ++i)
      {
        const auto x = mesh.getVertexCoordinates(i);
        size[i] = forced ? pitch(x) / 2 : pitch(x, std::abs(size[i]));
      }
      MMG::Adapt()
        .setHMin(h / 4)
        .setHMax(ceiling)
        .setHausdorff(hausdorff())
        .setAngleDetection(false)
        .adapt(mesh, size);
    }

    /// @returns Switched cells of @p mesh. Append interface size defects to @p bad.
    IndexVector contacts(const MMG::Mesh& mesh, std::vector<SpatialPoint>& bad) const
    {
      const size_t d = mesh.getSpaceDimension();
      bool unresolved = false;
      for (auto face = mesh.getFace(); face; ++face)
      {
        if (face->getAttribute() != Interface)
          continue;
        // Side of the equilateral triangle of the same area.
        const Real length = d == 2 ? face->getMeasure()
                                   : std::sqrt(4 * face->getMeasure() / std::sqrt(3.));
        const Point x(*face, Polytope::Traits(face->getGeometry()).getCentroid());
        const Real local = spacing ? pitch(x.getPhysicalCoordinates()) : h;
        if (length > 2 * local || length < local / 8)
        {
          bad.push_back(x.getPhysicalCoordinates());
          unresolved |= length < local / 8;
        }
      }
      // Two long interfaces cost as much as changing a strip of width contact.
      MinSTCut<Mesh<Context::Local>> cut(mesh);
      auto p = cut.getParameters();
      p.fidelity = 2 / contact;
      p.smoothing = [&](const Polytope& face) -> Real {
        const auto& fixed = d == 2 ? mesh.getRequiredEdges() : mesh.getRequiredTriangles();
        return fixed.count(face.getIndex()) ? 0 : 1;
      };
      auto labels = cut.setParameters(p).classify(
        [&](const Polytope& t) -> Real {
          const Real sign = t.getAttribute() == Water ? -1 : 1;
          if (!spacing)
            return sign;
          // The local cost per switched volume is 2 / (contact * pitch / h).
          const Point x(t, Polytope::Traits(t.getGeometry()).getCentroid());
          return sign * h / pitch(x.getPhysicalCoordinates());
        });
      IndexVector changed;
      std::ranges::copy_if(labels.inside, std::back_inserter(changed),
        [&](Index i) { return mesh.getAttribute(d, i) == Air; });
      std::ranges::copy_if(labels.outside, std::back_inserter(changed),
        [&](Index i) { return mesh.getAttribute(d, i) == Water; });
      // Accept a change of connectivity or a film next to a slip wall.
      if (changed.empty() || unresolved)
        return changed;
      auto same = [](const auto& a, const auto& b) {
        return a.getAttribute() == b.getAttribute();
      };
      auto trial = mesh;
      for (Index i : changed)
        trial.setAttribute({d, i}, mesh.getAttribute(d, i) == Water ? Air : Water);
      if (mesh.ccl(same).getComponents().size() ==
        trial.ccl(same).getComponents().size())
      {
        auto interior = [&](Index j) {
          const auto x = mesh.getVertexCoordinates(j);
          const Real strip = spacing ? contact * pitch(x) / h : contact;
          return std::ranges::all_of(mesh.getCorners(), [&](Index i) {
            const auto delta = x - mesh.getVertexCoordinates(i);
            return std::abs(delta.x()) >= strip &&
              (d == 2 || std::abs(delta.y()) >= strip);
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
      const size_t d = old.mesh.getSpaceDimension();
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
      // A graph cut can join sheets at a vertex or along an edge. Reject
      // that proposal and adapt the affected region with its old labels.
      if (!prepare(patch, !close.empty()))
        return remesh(old, previous, {}, centres, extra);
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
          pinCell(patch, cell->getIndex());
        }
        else if (cell->getAttribute() == Water)
          dry = false;
      }
      if (force)
        pinInterface(patch);
      using Clock = std::chrono::steady_clock;
      const auto begin = Clock::now();
      auto fitted = patch;
      adapt(fitted, force);
      const auto adapted = Clock::now();
      auto rebuilt = rebuild(fitted);
      prepare(rebuilt);
      auto next = std::make_unique<State>(std::move(rebuilt));
      const auto image = pin(patch, next->mesh);
      for (const auto& [i, j] : image)
      {
        const auto& from = old.space.getDOFs(0, i);
        const auto& to = next->space.getDOFs(0, j);
        for (Index k = 0; k < d; ++k)
          next->velocity[to[k]] = old.velocity[from[k]];
      }
      next->switched = close.size();
      // On a dry patch every water cell and its trace are already pinned.
      next->adaptTime = std::chrono::duration<Real>(adapted - begin).count();
      next->pinned = required(patch).size();
      next->patchCells = patch.getCellCount() - next->pinned;
      const auto transfer = Clock::now();
      next->scale = 1;
      if (d == 3 && !force)
        improve(next->mesh);
      const Real width = close.empty() && !extra ? 0 : (3 + extra) * size;
      if (!restore(next->mesh, old.mesh.getMeasure(d, Water), width,
            std::span(centres).subspan(bad.size(), extra ? 0 : close.size())) ||
        (!dry && !project(old, patch, *next, previous)))
      {
        // Add one coarse edge of support for area or energy feasibility.
        if (extra >= 12)
          Alert::Exception() << "Infeasible reconstruction." << Alert::Raise;
        return remesh(old, previous, close, bad, extra + 3);
      }
      next->projectTime = std::chrono::duration<Real>(Clock::now() - transfer).count();
      // No operation after pinning changes connectivity. Check the two
      // mutable traces again after both displacement and projection.
      for (const auto& [i, j] : image)
      {
        const auto x = old.mesh.getVertexCoordinates(i);
        const auto y = next->mesh.getVertexCoordinates(j);
        if (std::memcmp(x.getData().data(), y.getData().data(), d * sizeof(Real)))
          Alert::Exception() << "Exterior coordinate changed." << Alert::Raise;
        const auto& from = old.space.getDOFs(0, i);
        const auto& to = next->space.getDOFs(0, j);
        for (Index k = 0; k < d; ++k)
        {
          const Real u = old.velocity[from[k]], v = next->velocity[to[k]];
          if (std::memcmp(&u, &v, sizeof(Real)))
            Alert::Exception() << "Exterior velocity changed." << Alert::Raise;
        }
      }
      prepare(next->mesh);
      return next;
    }

    /// Project with a prescribed trace. Return false for an infeasible budget.
    bool project(const State& old, const MMG::Mesh& patch, State& next,
      const Balance& target) const
    {
      const auto& mesh = next.mesh;
      const size_t d = mesh.getSpaceDimension();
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

      // Boundary lift, cross mass, translations and water flux.
      Math::RealMatrix rhs = Math::RealMatrix::Zero(n, d + 3);
      auto& data = next.velocity.getData();
      if (transfer)
      {
        IndexVector cells;
        for (Index i = 0; i < patch.getCellCount(); ++i)
        {
          if (!required(patch).count(i))
            cells.push_back(i);
        }
        if (d == 3)
          tetrahedralLoad(old, cells, next, rhs);
        else
        {
          for (auto cell = mesh.getCell(); cell; ++cell)
          {
            if (required(mesh).count(cell->getIndex()))
              continue;
            const Real rho = flow.fluid(*cell->getAttribute()).density;
            if (rho == 0)
              continue;
            const auto load = moments(old, cells, *cell);
            for (Index i = 0; i < 3; ++i)
            {
              const auto& ids = V.getDOFs(0, cell->getVertices()[i]);
              rhs(ids[0], 1) += rho * load(i, 0);
              rhs(ids[1], 1) += rho * load(i, 1);
            }
          }
        }
        for (const auto& [i, g] : normals(mesh))
        {
          for (Index k = 0; k < d; ++k)
            rhs(V.getDOFs(0, i)[k], d + 2) = g.integral[k];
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
        const auto& ids = V.getDOFs(0, i);
        for (Index k = 0; k < d; ++k)
          rhs(ids[k], k + 2) = weights[ids[k]];
      }
      const Math::RealMatrix B = R.transpose() * rhs;
      const Math::RealMatrix z = solver.solve(B);
      // Mass-orthogonal projection onto the affine constraint space.
      const Index count = B.col(d + 2).isZero(0) ? d : d + 1;
      if (transfer && count == d && std::abs(target.flux - boundary.flux) > 1.e-10)
        return false;
      const auto C = B.middleCols(2, count), lifts = z.middleCols(2, count);
      Eigen::LDLT<Eigen::MatrixXd> factor(C.transpose() * lifts);
      if (!factor.isPositive() || factor.vectorD().minCoeff() <= 0)
        return false;
      Math::Vector<Real> b(d + 1);
      for (Index k = 0; k < d; ++k)
        b[k] = target.momentum[k] - boundary.momentum[k];
      b[d] = target.flux - boundary.flux;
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
      constexpr Real roundoff = 1.e-11; // Absolute allowance in J (J/m in 2D).
      if (low > limit + roundoff)
        return false;
      const Real scale =
        high > 0 ? std::sqrt(std::clamp((limit - low) / high, 0., 1.)) : 1;
      for (const auto& e : entries)
        data[e.row()] += scale * delta[e.col()];
      next.scale = scale;
      return true;
    }

    /// @returns A mesh with faces derived from the cells of @p fitted.
    static MMG::Mesh rebuild(const MMG::Mesh& fitted)
    {
      const size_t d = fitted.getSpaceDimension();
      // MMG2D can pack duplicate edges of required cells. Derive faces from cells.
      auto builder = Mesh<Context::Local>::Build();
      builder.initialize(d).setVertices(fitted.getVertices());
      for (auto cell = fitted.getCell(); cell; ++cell)
      {
        const auto v = cell->getVertices();
        if (d == 2)
          builder.polytope(cell->getGeometry(), {v[0], v[1], v[2]});
        else
          builder.polytope(cell->getGeometry(), {v[0], v[1], v[2], v[3]});
        builder.attribute(cell.key(), cell->getAttribute());
      }
      return builder.finalize();
    }

    /// @returns Image of the required vertices of @p old on the rebuilt mesh @p next.
    static IndexMap<Index> pin(const MMG::Mesh& old, MMG::Mesh& next)
    {
      const size_t d = old.getSpaceDimension();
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
        const auto y = next.getVertexCoordinates(j);
        if (std::memcmp(x.getData().data(), y.getData().data(), d * sizeof(Real)))
          next.setVertexCoordinates(j, x);
      }
      for (size_t dim = d - 1; dim <= d; ++dim)
      {
        const auto& faces = d == 2 ? old.getRequiredEdges() : old.getRequiredTriangles();
        for (Index i : dim == d ? required(old) : faces)
        {
          auto key = old.getPolytope(dim, i)->getVertices();
          for (auto& j : key)
            j = image.at(j);
          const auto k = next.getConnectivity().getIndex(dim, key);
          if (!k || (dim == d && next.getAttribute(d, *k) != old.getAttribute(d, i)))
            Alert::Exception() << "MMG cut a required entity." << Alert::Raise;
          if (dim == d)
            pinCell(next, *k);
          else
          {
            next.setAttribute({dim, *k}, old.getAttribute(dim, i));
            if (dim == 1)
              next.setRequiredEdge(*k);
            else
              next.setRequiredTriangle(*k);
          }
        }
      }
      return image;
    }

    private:
      /// Improve remaining slivers of @p mesh within the patch before restoring volume.
      void improve(MMG::Mesh& mesh) const;

      /// @returns Whether every interface vertex of @p mesh has one link, open only on @p walls.
      static bool manifold(const MMG::Mesh& mesh, const IndexMap<size_t>& walls);

      /// Integrate the old P1 field on @p cells against the wet hats of @p next into @p rhs.
      void tetrahedralLoad(const State& old, const IndexVector& cells, State& next,
        Math::RealMatrix& rhs) const;

      /// @returns Integrals of @p old on @p cells against the three hats of @p cell.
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
          SpatialPoint hat, u;
        };
        std::vector<Sample> polygon, cut;
        Real covered = 0;
        for (Index j : cells)
        {
          polygon.clear();
          const auto source = old.mesh.getCell(j);
          for (Index i : source->getVertices())
          {
            const SpatialPoint y =
              inverse * (old.mesh.getVertexCoordinates(i) - x.getPhysicalCoordinates());
            const auto& dofs = old.space.getDOFs(0, i);
            polygon.push_back({{1 - y.x() - y.y(), y.x(), y.y()},
              {old.velocity[dofs[0]], old.velocity[dofs[1]]}});
          }
          for (Index k = 0; k < 3 && !polygon.empty(); ++k)
          {
            cut.clear();
            const auto* a = &polygon.back();
            for (const auto& b : polygon)
            {
              const Real p = a->hat[k], q = b.hat[k];
              if ((p < 0 && q > 0) || (p > 0 && q < 0))
              {
                const Real r = p / (p - q);
                cut.push_back({a->hat + r * (b.hat - a->hat), a->u + r * (b.u - a->u)});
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
            const SpatialPoint v = b.hat - a.hat, w = c.hat - a.hat;
            const Real fraction = v[1] * w[2] - v[2] * w[1];
            covered += fraction;
            // Degree two is exact at the three edge midpoints.
            const auto add = [&](const Sample& p, const Sample& q) {
              load += (fraction / 12) * Math::SpatialMatrix<Real>(p.hat + q.hat) *
                (p.u + q.u).transpose();
            };
            add(a, b);
            add(b, c);
            add(c, a);
          }
        }
        constexpr Real coverageTolerance = 1.e-9; // Relative triangle area.
        if (std::abs(covered - 1) > coverageTolerance)
          Alert::Exception() << "Patch overlap covers " << covered << Alert::Raise;
        return cell.getMeasure() * load;
      }
  };
}
#endif
