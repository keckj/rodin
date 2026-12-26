/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/FreeSurface.cpp
 * @brief Two-phase ALE flow on a fitted triangular mesh.
 *
 * Run in an empty directory with the case, divisions, maximum time step,
 * final time and maximum remeshing period in steps (zero for automatic
 * events only). An optional contact length defaults to the mesh size.
 * For example
 * @code
 * PETSc_FreeSurface bubble 32 0.0025 3 0 -ksp_type preonly -pc_type lu \
 *   -pc_factor_mat_solver_type mumps -ksp_error_if_not_converged
 * @endcode
 */
#include <chrono>
#include <fstream>
#include <iomanip>
#include <numbers>

#include <Rodin/PETSc.h>
#include <Rodin/Distance/Eikonal.h>
#include <Rodin/Location/AABB.h>

#include "Flow.h"

namespace FreeSurface
{
  using namespace Geometry;
  using namespace Variational;
  using Math::SpatialPoint;
  constexpr Real pi = std::numbers::pi_v<Real>;

  /// One fixed connectivity, with the velocity space borrowing the mesh.
  struct State
  {
    MMG::Mesh mesh;
    VectorP1<Mesh<Context::Local>> space;
    MMG::VectorGridFunction velocity;

    // Diagnostics of the transfer onto this mesh.
    size_t patchCells = 0;
    Real scale = 0, fluxError = 0;

    /// @param fitted Classified mesh on which to create the space.
    explicit State(MMG::Mesh&& fitted)
      : mesh(std::move(fitted)),
        space(mesh, mesh.getSpaceDimension()),
        velocity(space)
    {
      velocity = Zero(mesh.getSpaceDimension());
    }
  };

  /**
   * @param mesh Triangulation to inspect.
   * @param bad If supplied, collect centres of poorly shaped triangles.
   * @returns Minimum scaled and signed Jacobians.
   */
  Pair<Real, Real> quality(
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
      {
        Alert::Exception() << "Non-positive determinant at " << cell->getIndex()
                           << Alert::Raise;
      }
      determinant = std::min(det, determinant);
      const Real q = 2 * det / J.squaredNorm();
      if (bad && q < qualityFloor)
        bad->push_back(center.getPhysicalCoordinates());
      minimum = std::min(minimum, q);
    }
    return {minimum, determinant};
  }

  /// @returns A water-negative FMM field in the scalar P1 space @p space.
  MMG::RealGridFunction distance(const RealP1<Mesh<Context::Local>>& space)
  {
    MMG::RealGridFunction phi(space);
    Distance::Eikonal(phi).setInterior(Water).setInterface(Interface).solve().sign();
    return phi;
  }

  struct Balance
  {
    SpatialPoint momentum{0, 0};
    Real kinetic = 0, potential = 0, length = 0, center = 0, rise = 0;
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

  /**
   * @brief Restore water area by normal motion of the fluid interface.
   * @param mesh Fitted triangulation to correct.
   * @param area Target area.
   * @param moment Air first moment in height before a change of mesh.
   * @param h Target edge length for reconstruction, zero for an ALE step.
   */
  void restore(MMG::Mesh& mesh, Real area, Real moment = 0, Real h = 0)
  {
    // Unit width. Stop above accumulated roundoff in the simplex sums.
    constexpr Real tolerance = 1.e-13;
    constexpr size_t iterations = 8; // Guard against an unresolved contour.
    FaceNormal normal(mesh);
    normal.traceOf(Water);
    for (size_t step = 0; step < iterations; ++step)
    {
      const Real da = area - mesh.getArea(Water);
      if (std::abs(da) < tolerance)
        return;

      // Shape derivatives against the two endpoint hats, with a lumped
      // interface metric so unequal edge lengths do not corrugate the curve.
      struct Gradient
      {
        SpatialPoint a{0, 0};
        Real length = 0;
      };
      IndexMap<Gradient> g;
      for (auto face = mesh.getFace(); face; ++face)
      {
        if (face->getAttribute() != Interface)
          continue;
        const Point x(*face, Polytope::Traits(face->getGeometry()).getCentroid());
        const Real l = face->getMeasure() / 2;
        const auto n = l * normal(x);
        for (Index i : face->getVertices())
        {
          if (mesh.getRequiredVertices().count(i))
            continue;
          g[i].a += n;
          g[i].length += l;
        }
      }
      for (auto face = mesh.getBoundary(); face; ++face)
      {
        const size_t axis = face->getAttribute().value() - Wall;
        for (Index i : face->getVertices())
        {
          if (g.count(i))
            g[i].a[axis] = 0;
        }
      }
      Real aa = 0;
      for (const auto& [i, v] : g)
        aa += v.a.squaredNorm() / v.length;
      if (!(aa > 0))
        Alert::Exception() << "No free interface normals." << Alert::Raise;
      const Real alpha = da / aa;
      // The constant mode repairs area. On the first reconstruction pass
      // also reduce the height moment error along the centred linear mode.
      // Regularise its variance at scale h for nearly flat patches.
      Real mean = 0, slope = 0;
      if (h && !step)
      {
        for (const auto& [i, v] : g)
          mean += mesh.getVertexCoordinates(i).y() * v.a.squaredNorm() / v.length;
        mean /= aa;
        Real variance = 0;
        for (const auto& [i, v] : g)
        {
          const Real y = mesh.getVertexCoordinates(i).y() - mean;
          variance += y * y * v.a.squaredNorm() / v.length;
        }
        Real change = -moment;
        for (auto cell = mesh.getCell(); cell; ++cell)
        {
          if (cell->getAttribute() != Air)
            continue;
          const Point x(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
          change += x.y() * cell->getMeasure();
        }
        slope = (change - mean * da) / (variance + h * h * aa);
      }
      VectorP1<Mesh<Context::Local>> space(mesh, 2);
      MMG::VectorGridFunction move(space);
      move = Zero(2);
      for (const auto& [i, v] : g)
      {
        const auto& ids = space.getDOFs(0, i);
        const auto dx =
          (alpha + slope * (mesh.getVertexCoordinates(i).y() - mean)) * v.a / v.length;
        for (Index k = 0; k < 2; ++k)
          move[ids[k]] = dx[k];
      }
      mesh.displace(strainLimit(mesh, Jacobian(move), 1) * move);
    }
    Alert::Exception() << "Contour correction did not converge." << Alert::Raise;
  }

  /**
   * @brief Evolution of a two-phase box through successive fitted meshes.
   *
   * ## Architecture
   *
   * A time step preserves the incidence graph. Only reconstruction may
   * change the graph. The source mesh and velocity stay alive until
   * the common refinement has been integrated.
   */
  class Experiment
  {
    public:
      /**
       * @param name One of still, wave, bubble or drop.
       * @param n Number of divisions across the unit width.
       * @param contact Contact length, zero to use the nominal mesh size.
       */
      Experiment(StringView name, size_t n, Real contact)
        : m_name(name),
          m_n(n),
          m_h(1.0 / n),
          m_contact(contact == 0 ? m_h : contact),
          m_flow(name == "bubble" ? Flow{{1000, 10}, {100, 1}, 0.98, 24.5, true}
                                  : Flow{{1000, 0.001}, {1, 0.000018}, 9.81,
                                      name == "drop" ? 0.072 : 0, false})
      {
        if (!(m_contact > 0) || n < 4 || n % 2 ||
          (name != "still" && name != "wave" && name != "bubble" && name != "drop"))
        {
          Alert::Exception() << "Expected still, wave, bubble or drop, even n >= 4"
                                " and a positive contact length."
                             << Alert::Raise;
        }
      }

      /**
       * @param dt Maximum time step in seconds.
       * @param end Final physical time.
       * @param period Maximum steps between reconstructions, zero to disable scheduling.
       */
      void run(Real dt, Real end, size_t period) const;

    private:
      StringView m_name;
      size_t m_n;
      Real m_h, m_contact;
      Flow m_flow;

      /// @returns Integrated fluid diagnostics for @p state.
      Balance measure(const State& state) const
      {
        Balance b;
        for (auto cell = state.mesh.getCell(); cell; ++cell)
        {
          const auto material = cell->getAttribute().value();
          if (material != Air && material != Water)
            continue;
          const Real rho = m_flow.fluid(material).density;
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
              b.rise += w * value.y();
            }
            b.potential += w * rho * m_flow.gravity * x.y();
            b.kinetic += w * rho * value.squaredNorm() / 2;
            b.momentum += (w * rho) * value;
          }
        }
        for (auto edge = state.mesh.getFace(); edge; ++edge)
        {
          if (edge->getAttribute() == Interface)
            b.length += edge->getMeasure();
        }
        return b;
      }

      /**
       * @brief Integrate the old P1 velocity against the three hats of @p cell.
       * @param old Source field.
       * @param cells Old patch triangles.
       * @param cell Target triangle.
       * @returns One row per test function, without the target density.
       */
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
            // P1 mass on a subtriangle is |T| (I + 11^T) / 12.
            load += (fraction / 12) *
              (Math::SpatialMatrix<Real>(a.hat + b.hat + c.hat) *
                  (a.u + b.u + c.u).transpose() +
                Math::SpatialMatrix<Real>(a.hat) * a.u.transpose() +
                Math::SpatialMatrix<Real>(b.hat) * b.u.transpose() +
                Math::SpatialMatrix<Real>(c.hat) * c.u.transpose());
          }
        }
        constexpr Real coverageTolerance =
          1.e-9; // Relative area on each target triangle.
        if (std::abs(covered - 1) > coverageTolerance)
          Alert::Exception() << "Patch overlap covers " << covered << Alert::Raise;
        return cell.getMeasure() * load;
      }

      /**
       * @brief Closest velocity on the admissible kinetic energy sphere.
       *
       * Lift the fixed data, momentum and net interface flux in the mass
       * metric. The minimum-energy lift is orthogonal to admissible variations.
       * The closest point at fixed energy is therefore radial in this subspace.
       * On an unchanged mesh only the momentum and energy constraints apply.
       * @param old Old velocity on the source mesh.
       * @param patch Source with exterior cells marked required.
       * @param next New state with exterior velocities copied, free values zero.
       * @param target Momentum and available energy.
       * @returns False if the patch is too small to meet the constraints.
       */
      bool project(const State& old, const MMG::Mesh& patch, State& next,
        const Balance& target) const
      {
        const auto& mesh = next.mesh;
        const bool transfer = &old != &next;
        IndexSet fixed;
        for (Index i : mesh.getRequiredVertices())
        {
          for (Index j : next.space.getDOFs(0, i))
            fixed.insert(j);
        }
        for (auto face = mesh.getBoundary(); face; ++face)
        {
          const size_t axis = face->getAttribute().value() - Wall;
          for (Index i : face->getVertices())
          {
            const auto& dofs = next.space.getDOFs(0, i);
            fixed.insert(dofs[axis]);
            if (m_flow.noSlipLids && axis == 1)
              fixed.insert(dofs[0]);
          }
        }
        IndexMap<Index> free;
        for (Index j = 0; j < next.space.getSize(); ++j)
        {
          if (!fixed.count(j))
            free.emplace(j, free.size());
        }
        IndexVector cells;
        for (Index i = 0; i < patch.getCellCount(); ++i)
        {
          if (!patch.getRequiredTriangles().count(i))
            cells.push_back(i);
        }
        const size_t n = free.size();
        if (!n)
          return false;
        std::vector<Math::SparseTriplet<Real>> entries;
        // Columns: boundary lift, cross mass, x and y momentum, net flux.
        Math::RealMatrix rhs = Math::RealMatrix::Zero(n, 5);
        for (auto cell = mesh.getCell(); cell; ++cell)
        {
          if (mesh.getRequiredTriangles().count(cell->getIndex()))
            continue;
          const Real rho = m_flow.fluid(*cell->getAttribute()).density;
          Math::SpatialMatrix<Real> load(3, 2);
          if (transfer)
            load = moments(old, cells, *cell);
          const auto& vertices = cell->getVertices();
          const Real mass = rho * cell->getMeasure();
          for (Index i = 0; i < 3; ++i)
          {
            for (Index k = 0; k < 2; ++k)
            {
              auto it = free.find(next.space.getDOFs(0, vertices[i])[k]);
              if (it == free.end())
                continue;
              const Index row = it->second;
              if (transfer)
                rhs(row, 1) += rho * load(i, k);
              rhs(row, 2 + k) += mass / 3;
              for (Index j = 0; j < 3; ++j)
              {
                const Real mij = mass * (1 + (i == j)) / 12;
                const Index d = next.space.getDOFs(0, vertices[j])[k];
                if (!transfer)
                  rhs(row, 1) += mij * next.velocity[d];
                if (fixed.count(d))
                  rhs(row, 0) -= mij * next.velocity[d];
                else
                  entries.emplace_back(row, free.at(d), mij);
              }
            }
          }
        }
        Real flux = 0;
        if (transfer)
        {
          // Preserve the constant pressure test on each phase. A closed
          // patch without any free interface hats has an empty flux column.
          FaceNormal source(old.mesh);
          source.traceOf(Water);
          for (auto face = old.mesh.getFace(); face; ++face)
          {
            if (face->getAttribute() != Interface)
              continue;
            const Point x(*face, Polytope::Traits(face->getGeometry()).getCentroid());
            flux -= face->getMeasure() * old.velocity(x).dot(source(x));
          }
          FaceNormal normal(mesh);
          normal.traceOf(Water);
          for (auto face = mesh.getFace(); face; ++face)
          {
            if (face->getAttribute() != Interface)
              continue;
            const Point x(*face, Polytope::Traits(face->getGeometry()).getCentroid());
            const auto g = (face->getMeasure() / 2) * normal(x);
            for (Index i : face->getVertices())
            {
              for (Index k = 0; k < 2; ++k)
              {
                const auto d = next.space.getDOFs(0, i)[k];
                if (fixed.count(d))
                  flux += g[k] * next.velocity[d];
                else
                  rhs(free.at(d), 4) += g[k];
              }
            }
          }
        }
        Math::SparseMatrix<Real> M(n, n);
        M.setFromTriplets(entries.begin(), entries.end());
        Eigen::SimplicialLDLT<Math::SparseMatrix<Real>> solver(M);
        if (solver.info() != Eigen::Success)
          Alert::Exception() << "Singular patch mass." << Alert::Raise;
        // Orthogonalise the three constraint lifts in the mass metric.
        const Math::RealMatrix z = solver.solve(rhs);
        for (const auto& [j, i] : free)
          next.velocity[j] = 0;
        const auto boundary = measure(next);
        Math::Vector<Real> base = z.col(0), delta = z.col(1);
        Math::Vector<Real> h = z.col(4);
        for (Index k = 0; k < 2; ++k)
        {
          const auto c = rhs.col(2 + k);
          const auto lift = z.col(2 + k);
          const Real norm = c.dot(lift);
          if (!(norm > 0))
            return false;
          base +=
            ((target.momentum[k] - boundary.momentum[k] - c.dot(base)) / norm) * lift;
          delta -= (c.dot(delta) / norm) * lift;
          h -= (c.dot(h) / norm) * lift;
        }
        const auto f = rhs.col(4);
        if (transfer && f.dot(h) > 0)
        {
          base -= ((flux + f.dot(base)) / f.dot(h)) * h;
          delta -= (f.dot(delta) / f.dot(h)) * h;
        }
        for (const auto& [j, i] : free)
          next.velocity[j] = base[i];
        const Real low = measure(next).kinetic;
        const Real gain = boundary.potential - target.potential +
          m_flow.tension * (boundary.length - target.length);
        const Real limit = target.kinetic - std::max(0., gain);
        const Real high = delta.dot(M * delta) / 2;
        constexpr Real roundoff = 1.e-11; // Absolute energy allowance in J/m.
        if (low > limit + roundoff)
          return false;
        const Real scale = high > 0 ? std::sqrt(std::max(0., limit - low) / high) : 1;
        for (const auto& [j, i] : free)
          next.velocity[j] += scale * delta[i];
        if (transfer)
        {
          next.patchCells = cells.size();
          next.scale = scale;
          next.fluxError = std::abs(flux + f.dot(base + scale * delta));
        }
        return true;
      }

      /// @param mesh Triangulation whose walls and material faces are to be labelled.
      static void prepare(MMG::Mesh& mesh)
      {
        auto& incidence = mesh.getConnectivity();
        incidence.compute(1, 2);
        incidence.compute(2, 1);
        incidence.compute(0, 2);
        incidence.compute(0, 0);
        incidence.compute(2, 2);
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

      /**
       * @brief Reject any MMG cut through a required cell or boundary.
       * @param old Input with the exterior and solid cells marked required.
       * @param next Renumbered MMG output.
       * @returns Correspondence of pinned vertices after restoring coordinates.
       */
      static IndexMap<Index> pin(const MMG::Mesh& old, MMG::Mesh& next)
      {
        if (old.getRequiredVertices().empty())
          return {};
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
        const auto check = [&](size_t d, const auto& entities) {
          for (Index i : entities)
          {
            auto key = old.getPolytope(d, i)->getVertices();
            for (auto& j : key)
              j = image.at(j);
            const auto k = next.getConnectivity().getIndex(d, key);
            if (!k || (d == 2 && next.getAttribute(d, *k) != old.getAttribute(d, i)))
            {
              Alert::Exception()
                << "MMG cut a required entity " << d << " " << i << Alert::Raise;
            }
            if (d == 1)
            {
              next.setAttribute({1, *k}, old.getAttribute(d, i));
              next.setRequiredEdge(*k);
            }
            else
              next.setRequiredTriangle(*k);
          }
        };
        check(2, old.getRequiredTriangles());
        check(1, old.getRequiredEdges());
        return image;
      }

      // MMG2D can pack duplicate same-material edges of required cells.
      // Reconstruct incidence from the triangles before tagging edges again.
      static void rebuild(MMG::Mesh& mesh)
      {
        auto builder = Mesh<Context::Local>::Build();
        builder.initialize(2)
          .setVertices(mesh.getVertices())
          .reserve(2, mesh.getCellCount());
        for (auto cell = mesh.getCell(); cell; ++cell)
        {
          const auto v = cell->getVertices();
          builder.polytope(cell->getGeometry(), {v[0], v[1], v[2]})
            .attribute(cell.key(), cell->getAttribute());
        }
        mesh = builder.finalize();
      }

      /// @returns Initial fitted mesh, with the light phase inside the bubble.
      MMG::Mesh initial() const
      {
        const size_t height = m_name == "bubble" ? 2 : 1;
        MMG::Mesh mesh = Mesh<Context::Local>::UniformGrid(
          Polytope::Type::Triangle, {m_n + 1, height * m_n + 1});
        mesh.scale(m_h);
        const bool flat = m_name == "still" || m_name == "wave";
        for (auto cell = mesh.getCell(); cell; ++cell)
        {
          const Point center(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
          const bool water = m_name == "still" ? center.y() > 0.5 : center.y() < 0.5;
          mesh.setAttribute(cell.key(), flat && !water ? Air : Water);
        }
        prepare(mesh);
        if (m_name == "wave")
        {
          // Linearly extend a small first-mode displacement to the two lids.
          constexpr Real amplitude = 0.001;
          mesh.displace(VectorFunction(2, [](const Point& x) -> SpatialPoint {
            return {0, amplitude * std::cos(pi * x.x()) * (1 - std::abs(2 * x.y() - 1))};
          }));
        }
        if (flat)
          return mesh;

        P1 space(mesh);
        MMG::RealGridFunction phi(space);
        phi = [&](const Point& x) -> Real {
          if (m_name == "bubble")
            return 0.25 - std::hypot(x.x() - 0.5, x.y() - 0.5);
          return std::min(x.y() - 0.38, std::hypot(x.x() - 0.5, x.y() - 0.74) - 0.12);
        };
        auto fitted = MMG::LevelSetDiscretizer()
                        .split(Water, {Water, Air})
                        .split(Air, {Water, Air})
                        .setBoundaryReference(Interface)
                        .setAngleDetection(false)
                        .setHMin(m_h / 4)
                        .setHMax(3 * m_h)
                        .setHausdorff(m_h / 40)
                        .discretize(phi);
        return adapt(std::move(fitted), mesh, false);
      }

      /**
       * @brief Cut active triangles along the affine zero set.
       * @param old Source mesh with the exterior marked required.
       * @param phi Nodal distances, snapped within the Hausdorff tolerance.
       * @returns Fitted mesh with shared edge intersections.
       */
      MMG::Mesh split(const MMG::Mesh& old, MMG::RealGridFunction& phi) const
      {
        const auto& incidence = old.getConnectivity();
        for (Index i = 0; i < old.getVertexCount(); ++i)
        {
          if (std::abs(phi[i]) < m_h / 40)
            phi[i] = 0;
        }
        IndexMap<Index> cut;
        std::vector<SpatialPoint> points;
        for (auto face = old.getFace(); face; ++face)
        {
          const auto& edge = face->getVertices();
          const auto i = edge[0], j = edge[1];
          if (phi[i] * phi[j] >= 0)
            continue;
          // Active cells cannot change the sign on a frozen edge.
          if (old.getRequiredVertices().count(i) && old.getRequiredVertices().count(j))
            continue;
          cut[face->getIndex()] = old.getVertexCount() + points.size();
          const Real r = phi[i] / (phi[i] - phi[j]);
          const auto x = old.getVertexCoordinates(i);
          points.push_back(x + r * (old.getVertexCoordinates(j) - x));
        }
        auto builder = Mesh<Context::Local>::Build();
        builder.initialize(2)
          .nodes(old.getVertexCount() + points.size())
          .reserve(2, old.getCellCount() + 2 * points.size());
        for (Index i = 0; i < old.getVertexCount(); ++i)
          builder.vertex(old.getVertexCoordinates(i));
        for (const auto& p : points)
          builder.vertex(p);
        Index count = 0;
        auto add = [&](Index i, Index j, Index k, Attribute a) {
          builder.polytope(Polytope::Type::Triangle, {i, j, k})
            .attribute({2, count++}, a);
        };
        for (auto cell = old.getCell(); cell; ++cell)
        {
          const auto& v = cell->getVertices();
          if (old.getRequiredTriangles().count(cell->getIndex()) ||
            (phi[v[0]] == 0 && phi[v[1]] == 0 && phi[v[2]] == 0))
          {
            add(v[0], v[1], v[2], *cell->getAttribute());
            continue;
          }
          for (auto material : {Water, Air})
          {
            IndexVector polygon;
            Index i = v[2];
            for (Index j : v)
            {
              if (phi[i] * phi[j] < 0)
                polygon.push_back(cut.at(*incidence.getIndex(1, {i, j})));
              if (material == Water ? phi[j] <= 0 : phi[j] >= 0)
                polygon.push_back(j);
              i = j;
            }
            for (Index j = 2; j < polygon.size(); ++j)
              add(polygon[0], polygon[j - 1], polygon[j], material);
          }
        }
        return builder.finalize();
      }

      /**
       * @param mesh Triangulation with the fitted material contour.
       * @param old Mesh carrying the immutable part.
       * @param force Refine the scheduled test patch.
       * @returns Adapted mesh with material and wall labels.
       */
      MMG::Mesh adapt(MMG::Mesh mesh, const MMG::Mesh& old, bool force) const
      {
        const Real hmin = m_h / 4, hmax = 3 * m_h, tolerance = m_h / 40;
        prepare(mesh);
        pin(old, mesh);
        P1 space(mesh);
        const auto d = distance(space);
        MMG::RealGridFunction size(space);
        for (Index i = 0; i < mesh.getVertexCount(); ++i)
          size[i] = std::min(hmax, m_h + std::abs(d[i]) / 2);
        // Polygon curvature from the jump in unit tangent over the dual length.
        IndexMap<SpatialPoint> turn;
        IndexMap<Real> dual;
        for (auto face = mesh.getFace(); face; ++face)
        {
          if (face->getAttribute() != Interface)
            continue;
          const auto& edge = face->getVertices();
          const auto t =
            mesh.getVertexCoordinates(edge[1]) - mesh.getVertexCoordinates(edge[0]);
          for (Index i : edge)
          {
            turn.try_emplace(i, SpatialPoint{0, 0}).first->second +=
              (i == edge[0] ? t : -t) / t.norm();
            dual[i] += t.norm() / 2;
          }
        }
        for (const auto& [i, jump] : turn)
        {
          const Real curvature = jump.norm() / dual[i];
          if (curvature > 0)
          {
            // Chord sagitta kappa l^2 / 8.
            size[i] = std::clamp(std::sqrt(8 * tolerance / curvature), hmin, m_h);
          }
        }
        if (force)
          size = m_h / 2;
        MMG::Adapt()
          .setHMin(hmin)
          .setHMax(hmax)
          .setHausdorff(tolerance)
          .setAngleDetection(false)
          .adapt(mesh, size);
        if (!old.getRequiredTriangles().empty())
          rebuild(mesh);
        prepare(mesh);
        return mesh;
      }

      /// @returns Subcell gaps and sharp interface bends on @p mesh.
      std::vector<SpatialPoint> contacts(
        const MMG::Mesh& mesh, std::vector<SpatialPoint>& bad) const
      {
        struct Segment
        {
          SpatialPoint a, b, normal;
        };
        std::vector<Segment> edges;
        std::vector<SpatialPoint> close;
        for (auto face = mesh.getFace(); face; ++face)
        {
          if (face->getAttribute() != Interface)
            continue;
          const auto& edge = face->getVertices();
          const auto a = mesh.getVertexCoordinates(edge[0]);
          const auto b = mesh.getVertexCoordinates(edge[1]);
          if ((b - a).norm() > 2 * m_h || (b - a).norm() < m_h / 8)
            bad.push_back((a + b) / 2);
          const auto t = (b - a).normalized();
          SpatialPoint normal{t.y(), -t.x()};
          const auto& adj = mesh.getConnectivity().getIncidence({1, 2}, face->getIndex());
          const auto cell = mesh.getCell(adj.front());
          const Point center(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
          if ((normal.dot(center.getPhysicalCoordinates() - a) > 0) ==
            (cell->getAttribute() == Water))
            normal = -normal;
          edges.push_back({a, b, normal});
        }
        // A vertex-to-segment minimum suffices for disjoint planar segments.
        // Trigger at gaps with normals over 120 degrees apart, or turns
        // over acos(0.9) on adjacent edges of the reconstructed contour.
        const Real opposing = -0.5, smooth = 0.9;
        for (const auto& e : edges)
        {
          // A free-slip side reflects both the sheet and its normal.
          const Real nx = e.normal.x();
          if (1 - 2 * nx * nx < opposing)
          {
            for (const auto& x : {e.a, e.b})
            {
              const Real wall = std::round(x.x());
              if (2 * std::abs(x.x() - wall) < m_contact)
                close.push_back(SpatialPoint{wall, x.y()});
            }
          }
          for (const auto& f : edges)
          {
            const Real cosine = e.normal.dot(f.normal);
            if (cosine < smooth)
            {
              for (const auto& x : {e.a, e.b})
              {
                if ((x - f.a).norm() == 0 || (x - f.b).norm() == 0)
                  close.push_back(x);
              }
            }
            if (cosine >= opposing)
              continue;
            const auto v = f.b - f.a;
            for (const auto& x : {e.a, e.b})
            {
              const auto y =
                f.a + std::clamp((x - f.a).dot(v) / v.squaredNorm(), 0., 1.) * v;
              const Real gap = (x - y).norm();
              if (gap < m_contact && std::abs(e.normal.dot(x - y)) > gap / 2)
                close.push_back((x + y) / 2);
            }
          }
        }
        return close;
      }

      /**
       * @param old Fitted state before reconstruction.
       * @param previous Fluid integrals on this state.
       * @param close Filter centres returned by contacts().
       * @param bad Centres of bad cells and mis-sized interface edges.
       * @param extra Additional radius needed for energy feasibility.
       * @returns Reconstructed mesh and velocity.
       */
      std::unique_ptr<State> remesh(const State& old, const Balance& previous,
        const std::vector<SpatialPoint>& close, const std::vector<SpatialPoint>& bad = {},
        Real extra = 0) const
      {
        const bool force = close.empty() && bad.empty();
        auto patch = old.mesh;
        for (auto cell = patch.getCell(); cell; ++cell)
        {
          bool active = false;
          for (Index i : cell->getVertices())
          {
            const auto x = patch.getVertexCoordinates(i);
            for (const auto& c : close)
              active |= (x - c).norm() < (6 + extra) * m_contact;
            for (const auto& c : bad)
              active |= (x - c).norm() < (6 + extra) * m_h;
            if (force)
              active |= (x - SpatialPoint{0.5, 0.5}).norm() < (3 + extra) * m_h;
          }
          if (!active)
          {
            patch.setRequiredTriangle(cell->getIndex());
            for (Index i : cell->getVertices())
              patch.setRequiredVertex(i);
          }
        }
        if (force)
        {
          for (auto edge = patch.getFace(); edge; ++edge)
          {
            if (edge->getAttribute() != Interface)
              continue;
            patch.setRequiredEdge(edge->getIndex());
            for (Index i : edge->getVertices())
              patch.setRequiredVertex(i);
          }
        }
        auto fitted = patch;
        if (!close.empty())
        {
          P1 space(patch);
          auto phi = distance(space);
          // Sample a ring on the original field. Taper the average smoothly
          // to avoid a step where the filter ends. Radii in target edge units.
          const Real ring = 1.5, inner = 2, outer = 5;
          const auto original = phi;
          Location::AABB sampler(patch);
          constexpr size_t directions = 16;
          for (auto vertex = old.mesh.getVertex(); vertex; ++vertex)
          {
            const auto x = vertex->getCoordinates();
            Real radius = outer;
            for (const auto& c : close)
              radius = std::min(radius, (x - c).norm() / m_contact);
            if (radius >= outer || patch.getRequiredVertices().count(vertex->getIndex()))
              continue;
            Real total = 0;
            size_t count = 0;
            for (size_t j = 0; j < directions; ++j)
            {
              const Real angle = 2 * pi * j / directions;
              const SpatialPoint radial{std::cos(angle), std::sin(angle)};
              auto y = x + ring * m_contact * radial;
              y[0] = 1 - std::abs(1 - std::abs(y[0]));
              if (auto sample = sampler.locate(y))
              {
                total += original(*sample);
                ++count;
              }
            }
            if (count)
            {
              const Real r = std::clamp((outer - radius) / (outer - inner), 0., 1.);
              const auto i = vertex->getIndex();
              phi[i] += r * r * (3 - 2 * r) * (total / count - original[i]);
            }
          }
          // Shift the local zero set to preserve the area before meshing.
          auto volume = [&](Real shift) {
            Real da = 0;
            for (auto cell = patch.getCell(); cell; ++cell)
            {
              if (patch.getRequiredTriangles().count(cell->getIndex()))
                continue;
              std::array<Real, 3> d;
              size_t j = 0;
              for (Index i : cell->getVertices())
                d[j++] = phi[i] + (patch.getRequiredVertices().count(i) ? 0 : shift);
              std::sort(d.begin(), d.end());
              const auto [a, b, c] = d;
              const bool water = cell->getAttribute() == Water;
              const Real f = c <= 0 ? (a < 0 ? 1 : water)
                : a >= 0            ? 0
                : b >= 0            ? a * a / ((b - a) * (c - a))
                                    : 1 - c * c / ((c - b) * (c - a));
              da += cell->getMeasure() * (f - water);
            }
            return da;
          };
          Real lo = -m_contact, hi = m_contact;
          for (size_t j = 0; j < 30; ++j)
          {
            const Real shift = (lo + hi) / 2;
            if (volume(shift) > 0)
              lo = shift;
            else
              hi = shift;
          }

          for (Index i = 0; i < patch.getVertexCount(); ++i)
          {
            if (!patch.getRequiredVertices().count(i))
              phi[i] += lo;
          }
          fitted = split(patch, phi);
        }
        auto next = std::make_unique<State>(adapt(std::move(fitted), patch, force));
        const auto image = pin(patch, next->mesh);
        restore(next->mesh, old.mesh.getArea(Water), previous.center, m_h);
        quality(next->mesh);
        for (const auto& [i, j] : image)
        {
          for (Index k = 0; k < 2; ++k)
          {
            next->velocity[next->space.getDOFs(0, j)[k]] =
              old.velocity[old.space.getDOFs(0, i)[k]];
          }
        }
        if (!project(old, patch, *next, previous))
        {
          // A prescribed trace can leave insufficient kinetic energy
          // to pay for a rise in potential. Add one coarse edge per retry.
          if (extra >= 12)
            Alert::Exception() << "Infeasible patch energy." << Alert::Raise;
          return remesh(old, previous, close, bad, extra + 3);
        }
        prepare(next->mesh);
        return next;
      }
  };

  void Experiment::run(Real dt, Real end, size_t period) const
  {
    if (!(dt > 0 && end > 0))
      Alert::Exception() << "Positive dt and end time required." << Alert::Raise;
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    std::ofstream out("history.csv");
    out << std::setprecision(16)
        << "step,time,dt,vertices,cells,water,air,center,rise,circularity,mode,umax,"
           "kinetic,potential,surface,qmin,min_det,before_det,components,remeshes,"
           "trigger,water_loss,wall,gcl,trace_error,kb,pb,sb,dp,raw_drift,"
           "corrector_dt,excess,patch_cells,scale,flux_error,viscous,transient\n";
    auto state = std::make_unique<State>(initial());
    Real lastEnergy = 0;
    size_t remeshes = 0, last = 0, frame = 0;
    long double elapsed = 0;
    constexpr Real roundoff = 64 * std::numeric_limits<Real>::epsilon();
    constexpr size_t intervals = 12; // Output roughly uniform in time.
    for (size_t step = 0;; ++step)
    {
      Flow::Step accepted{};
      Real loss = 0, drift = 0, correction = 0, excess = 0;
      Real viscous = 0, transient = 0;
      Balance previous;
      if (step)
      {
        const Real target = state->mesh.getArea(Water);
        const auto old = state->velocity;
        accepted =
          m_flow.advance(state->mesh, state->velocity, std::min(dt, end - Real(elapsed)));
        // Two terms of the momentum balance tested with the new velocity,
        // on the solve mesh before either contour or energy correction.
        const auto gradient = Jacobian(state->velocity);
        const auto increment = state->velocity - old;
        for (auto cell = state->mesh.getCell(); cell; ++cell)
        {
          const auto material = cell->getAttribute().value();
          if (material != Air && material != Water)
            continue;
          const auto fluid = m_flow.fluid(material);
          const Point x(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
          const auto g = gradient(x);
          viscous += accepted.dt * fluid.viscosity * cell->getMeasure() *
            (g + g.transpose()).squaredNorm() / 2;
          const auto& rule = QF::QuadratureFormula::get(2, cell->getGeometry());
          const auto& points = cell->getQuadrature(rule);
          for (size_t j = 0; j < points.getSize(); ++j)
          {
            const auto& y = points.getPoint(j);
            transient += fluid.density * rule.getWeight(j) * y.getDistortion() *
              increment(y).squaredNorm() / 2;
          }
        }
        elapsed += accepted.dt;
        drift = state->mesh.getArea(Water) - target;
        restore(state->mesh, target);
        const auto trial = measure(*state);
        if (m_flow.tension > 0 &&
          trial.kinetic + trial.potential + m_flow.tension * trial.length > lastEnergy)
        {
          // If the lagged drift creates energy, include the acceleration
          // in the interface displacement, limited as in the ALE predictor.
          const auto delta = Jacobian(state->velocity) - Jacobian(old);
          correction = strainLimit(state->mesh, delta, accepted.dt / 2);
          state->mesh.displace(correction * (state->velocity - old));
          restore(state->mesh, target);
          // Keep the new fluid momentum. Limit any remaining positive
          // work with the same convex constraint as on reconstruction.
          auto budget = measure(*state);
          excess = std::max(0.,
            budget.kinetic + budget.potential + m_flow.tension * budget.length -
              lastEnergy);
          if (excess > 0)
          {
            budget.kinetic -= excess;
            if (!project(*state, state->mesh, *state, budget))
              Alert::Exception() << "Infeasible energy bound." << Alert::Raise;
          }
        }
      }
      const Real time = Real(elapsed);
      std::vector<SpatialPoint> bad;
      const auto before = quality(state->mesh, &bad);
      const auto close = contacts(state->mesh, bad);
      const char* cause = !close.empty()  ? "contact"
        : !bad.empty()                    ? "quality"
        : period && step - last >= period ? "period"
                                         : nullptr;
      if (step && cause)
      {
        const Real water = state->mesh.getArea(Water);
        previous = measure(*state);
        state = remesh(*state, previous, close, bad);
        loss = water - state->mesh.getArea(Water);
        last = step;
        ++remeshes;
      }
      const auto& mesh = state->mesh;
      const auto& u = state->velocity;
      const auto after = cause && step ? quality(mesh) : before;
      const auto components =
        mesh.ccl(2, [](const auto&, const auto&) { return true; }, Water);
      const auto now = measure(*state);
      const auto& [momentum, kinetic, potential, length, center, rise] = now;
      Real mode = 0, maximum = 0;
      const Real water = mesh.getArea(Water), air = mesh.getArea(Air);
      for (auto edge = mesh.getFace(); edge; ++edge)
      {
        if (edge->getAttribute() != Interface)
          continue;
        // Twice the trapezoidal integral of eta cos(pi x) with respect to x.
        const auto& ids = edge->getVertices();
        const auto x = mesh.getVertexCoordinates(ids[0]),
                   y = mesh.getVertexCoordinates(ids[1]);
        mode += std::abs(y.x() - x.x()) *
          ((x.y() - 0.5) * std::cos(pi * x.x()) + (y.y() - 0.5) * std::cos(pi * y.x()));
      }
      for (auto vertex = mesh.getVertex(); vertex; ++vertex)
      {
        const Point point(*vertex, Polytope::Traits(Polytope::Type::Point).getVertex(0));
        maximum = std::max(maximum, u(point).norm());
      }
      const Real surface = m_flow.tension * length;
      if (!std::isfinite(kinetic + potential + surface) ||
        !(length > 0 && water > 0 && air > 0))
        Alert::Exception() << "Invalid flow state." << Alert::Raise;
      lastEnergy = kinetic + potential + surface;
      const bool done = end - time <= roundoff * end;
      if (m_name == "bubble" || m_name == "drop")
      {
        if (time >= frame * end / intervals || done || (cause && !close.empty()))
        {
          mesh.save("step-" + std::to_string(step) + ".mesh", IO::FileFormat::MEDIT);
          if (time >= frame * end / intervals)
            ++frame;
        }
      }
      const Real wall = std::chrono::duration<Real>(Clock::now() - start).count();
      out << step << ',' << time << ',' << accepted.dt << ',' << mesh.getVertexCount()
          << ',' << mesh.getCellCount() << ',' << water << ',' << air << ','
          << center / air << ',' << rise / air << ',' << 2 * std::sqrt(pi * air) / length
          << ',' << mode << ',' << maximum << ',' << kinetic << ',' << potential << ','
          << surface << ',' << after.first() << ',' << after.second() << ','
          << before.second() << ',' << components.getComponents().size() << ','
          << remeshes << ',' << (cause ? cause : "none") << ',' << loss << ',' << wall
          << ',' << accepted.geometricError << ',' << accepted.interfaceError << ','
          << previous.kinetic << ',' << previous.potential << ','
          << previous.length * m_flow.tension << ','
          << (cause ? (momentum - previous.momentum).norm() : 0) << ',' << drift << ','
          << correction << ',' << excess << ',' << (cause ? state->patchCells : 0) << ','
          << (cause ? state->scale : 0) << ',' << (cause ? state->fluxError : 0) << ','
          << viscous << ',' << transient << std::endl;
      if (!out)
        Alert::Exception() << "Failed to write history.csv." << Alert::Raise;
      if (done)
        break;
    }
  }
}

int main(int argc, char** argv)
{
  if (argc < 6)
  {
    std::cerr << "Expected case n dt end period [contact length] and PETSc options.\n";
    return EXIT_FAILURE;
  }
  auto ierr = PetscInitialize(&argc, &argv, nullptr, nullptr);
  assert(ierr == PETSC_SUCCESS);
  int result = EXIT_SUCCESS;
  try
  {
    const auto contact = argc > 6 && argv[6][0] != '-' ? std::stod(argv[6]) : 0;
    FreeSurface::Experiment(argv[1], std::stoul(argv[2]), contact)
      .run(std::stod(argv[3]), std::stod(argv[4]), std::stoul(argv[5]));
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    result = EXIT_FAILURE;
  }
  ierr = PetscFinalize();
  assert(ierr == PETSC_SUCCESS);
  return result;
}
