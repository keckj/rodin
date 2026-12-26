/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/FreeSurface.cpp
 * @brief Two-phase ALE flow on a fitted triangular mesh.
 *
 * Run in an empty directory with the case, divisions, maximum time step,
 * final time and remeshing period in steps. For example
 * @code
 * PETSc_FreeSurface bubble 32 0.01 3 20 -ksp_type preonly -pc_type lu \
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

    /// @param fitted Classified mesh on which to create the space.
    explicit State(MMG::Mesh&& fitted)
      : mesh(std::move(fitted)),
        space(mesh, mesh.getSpaceDimension()),
        velocity(space)
    {
      velocity = Zero(mesh.getSpaceDimension());
    }
  };

  /// @returns Minimum scaled and signed Jacobians on @p mesh.
  Pair<Real, Real> quality(const MMG::Mesh& mesh)
  {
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
      minimum = std::min(minimum, 2 * det / J.squaredNorm());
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

  /**
   * @brief Restore water area by normal motion of the fluid interface.
   * @param mesh Fitted triangulation to correct.
   * @param area Target area.
   */
  void restore(MMG::Mesh& mesh, Real area)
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
      mesh.displace(VectorFunction(2, [&](const Point& x) -> SpatialPoint {
        const auto it = g.find(x.getPolytope().getIndex());
        if (it == g.end())
          return {0, 0};
        const auto& v = it->second;
        return alpha * v.a / v.length;
      }));
    }
    Alert::Exception() << "Contour correction did not converge." << Alert::Raise;
  }

  /**
   * @brief Evolution of a two-phase box through successive fitted meshes.
   *
   * ## Architecture
   *
   * A time step preserves the incidence graph. Only reconstruction may
   * change the graph. The old state stays alive until point location and
   * interpolation have completed on the new mesh.
   */
  class Experiment
  {
    public:
      /**
       * @param name One of still, wave, bubble or drop.
       * @param n Number of divisions across the unit width.
       */
      Experiment(StringView name, size_t n)
        : m_name(name),
          m_n(n),
          m_h(1.0 / n),
          m_flow(name == "bubble" ? Flow{{1000, 10}, {100, 1}, 0.98, 24.5, true}
                                  : Flow{{1000, 0.001}, {1, 0.000018}, 9.81,
                                      name == "drop" ? 0.072 : 0, false})
      {
        if (n < 4 || n % 2 ||
          (name != "still" && name != "wave" && name != "bubble" && name != "drop"))
        {
          Alert::Exception() << "Expected still, wave, bubble or drop and an even n >= 4."
                             << Alert::Raise;
        }
      }

      /**
       * @param dt Maximum time step in seconds.
       * @param end Final physical time.
       * @param period Maximum steps between reconstructions.
       */
      void run(Real dt, Real end, size_t period) const;

    private:
      StringView m_name;
      size_t m_n;
      Real m_h;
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
       * @brief Match total fluid momentum with an energy bound.
       * @param next Interpolated state, corrected in place.
       * @param old Integrals on the old mesh.
       */
      void conserve(State& next, const Balance& old) const
      {
        const auto& mesh = next.mesh;
        IndexSet fixed = mesh.getRequiredVertices();
        for (auto face = mesh.getBoundary(); face; ++face)
        {
          for (Index i : face->getVertices())
            fixed.insert(i);
        }
        // A scalar P1 lift, one at every free vertex, zero at the walls.
        Real mass = 0;
        for (auto cell = mesh.getCell(); cell; ++cell)
        {
          const auto material = cell->getAttribute().value();
          if (material != Air && material != Water)
            continue;
          for (Index i : cell->getVertices())
          {
            if (!fixed.count(i))
              mass += cell->getMeasure() * m_flow.fluid(material).density / 3;
          }
        }
        if (!(mass > 0))
          Alert::Exception() << "No free fluid nodes." << Alert::Raise;
        const auto change = (old.momentum - measure(next).momentum) / mass;
        for (Index i = 0; i < mesh.getVertexCount(); ++i)
        {
          if (fixed.count(i))
            continue;
          const auto& dofs = next.space.getDOFs(0, i);
          for (size_t j = 0; j < 2; ++j)
            next.velocity[dofs[j]] += change[j];
        }
        const auto trial = measure(next);
        const Real limit = old.kinetic -
          std::max(0.,
            trial.potential - old.potential +
              m_flow.tension * (trial.length - old.length));
        if (trial.kinetic <= limit)
          return;
        // Interpolate between two fields of the same momentum. Convexity
        // of kinetic energy bounds it by the chord through their energies.
        const auto candidate = next.velocity;
        for (Index i = 0; i < mesh.getVertexCount(); ++i)
        {
          if (mesh.getRequiredVertices().count(i))
            continue;
          const auto& dofs = next.space.getDOFs(0, i);
          for (size_t j = 0; j < 2; ++j)
            next.velocity[dofs[j]] = 0;
        }
        const auto base = (old.momentum - measure(next).momentum) / mass;
        for (Index i = 0; i < mesh.getVertexCount(); ++i)
        {
          if (fixed.count(i))
            continue;
          const auto& dofs = next.space.getDOFs(0, i);
          for (size_t j = 0; j < 2; ++j)
            next.velocity[dofs[j]] = base[j];
        }
        const Real low = measure(next).kinetic;
        if (low > limit)
          Alert::Exception() << "No admissible momentum lift." << Alert::Raise;
        const Real fraction = (limit - low) / (trial.kinetic - low);
        for (Index j = 0; j < next.space.getSize(); ++j)
          next.velocity[j] += fraction * (candidate[j] - next.velocity[j]);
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
          if (face->getAttribute() == Interface)
            mesh.setAttribute(face.key(), {});
        }
        mesh.trace({{{Water, Air}, Interface}});
        // Discard transient MMG constraints and rebuild the material constraints.
        mesh.getRequiredVertices().clear();
        mesh.getRequiredEdges().clear();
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
       * @param old Input with the Lagrangian cells marked required.
       * @param next Renumbered MMG output.
       */
      static void verify(const MMG::Mesh& old, MMG::Mesh& next)
      {
        if (old.getRequiredTriangles().empty())
          return;
        if (old.getRequiredTriangles().size() != next.getRequiredTriangles().size() ||
          old.getRequiredEdges().size() != next.getRequiredEdges().size())
          Alert::Exception() << "MMG changed the solid mesh." << Alert::Raise;
        Location::AABB locator(next);
        IndexMap<Index> image;
        for (Index i : old.getRequiredVertices())
        {
          const auto point = locator.locate(0, old.getVertexCoordinates(i));
          if (!point)
            Alert::Exception() << "MMG moved a required vertex." << Alert::Raise;
          image[i] = point->getPolytope().getIndex();
        }
        const auto check = [&](size_t d, const auto& entities) {
          for (Index i : entities)
          {
            auto key = old.getPolytope(d, i)->getVertices();
            for (auto& j : key)
              j = image.at(j);
            const auto k = next.getConnectivity().getIndex(d, key);
            if (!k || (d == 2 && next.getAttribute(d, *k) != old.getAttribute(d, i)))
              Alert::Exception() << "MMG cut a required entity." << Alert::Raise;
            if (d == 1)
              next.setAttribute({1, *k}, old.getAttribute(d, i));
          }
        };
        check(2, old.getRequiredTriangles());
        check(1, old.getRequiredEdges());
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
        return fit(phi, mesh);
      }

      /**
       * @param phi Signed distance, negative in water.
       * @param old Mesh carrying the field and the material labels.
       * @returns Fitted mesh graded by distance and curvature.
       */
      MMG::Mesh fit(const MMG::RealGridFunction& phi, const MMG::Mesh& old) const
      {
        // Allow subgrid edges at bends and grade to three times h in the bulk.
        const Real hmin = m_h / 4, hmax = 3 * m_h, tolerance = m_h / 40;
        MMG::LevelSetDiscretizer cut;
        // With an unsplit body, a sign change inside the body alone makes
        // MMG2D expect a cut. Adapt the fitted mesh directly in that case.
        bool recut = old.getRequiredTriangles().empty();
        if (!recut)
        {
          for (auto cell = old.getCell(); cell && !recut; ++cell)
          {
            if (old.getRequiredTriangles().count(cell->getIndex()))
              continue;
            Real lo = 0, hi = 0;
            for (Index i : cell->getVertices())
            {
              lo = std::min(lo, phi[i]);
              hi = std::max(hi, phi[i]);
            }
            recut = lo < 0 && hi > 0;
          }
        }
        for (const auto material : old.getAttributeIndex().getAttributes(2))
        {
          if (material != Air && material != Water)
            cut.noSplit(material);
        }
        auto mesh = recut ? cut.split(Water, {Water, Air})
                      .split(Air, {Water, Air})
                      .setBoundaryReference(Interface)
                      .setAngleDetection(false)
                      .setHMin(hmin)
                      .setHMax(hmax)
                      .setHausdorff(tolerance)
                              .discretize(phi)
                          : old;
        prepare(mesh);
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
        MMG::Adapt()
          .setHMin(hmin)
          .setHMax(hmax)
          .setHausdorff(tolerance)
          .setAngleDetection(false)
          .adapt(mesh, size);
        prepare(mesh);
        return mesh;
      }

      /// @returns Subcell gaps and sharp interface bends on @p mesh.
      std::vector<SpatialPoint> contacts(const MMG::Mesh& mesh) const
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
        constexpr Real opposing = -0.5, smooth = 0.9;
        for (const auto& e : edges)
        {
          // A free-slip side reflects both the sheet and its normal.
          const Real nx = e.normal.x();
          if (1 - 2 * nx * nx < opposing)
          {
            for (const auto& x : {e.a, e.b})
            {
              const Real wall = std::round(x.x());
              if (2 * std::abs(x.x() - wall) < m_h)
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
              if (gap < m_h && std::abs(e.normal.dot(x - y)) > gap / 2)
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
       * @returns Reconstructed mesh and velocity.
       */
      std::unique_ptr<State> remesh(const State& old, const Balance& previous,
        const std::vector<SpatialPoint>& close) const
      {
        P1 space(old.mesh);
        auto phi = distance(space);
        Location::AABB locator(old.mesh);
        locator.setExhaustiveFallback(true);
        if (!close.empty())
        {
          // Sample a ring on the original field. Taper the average smoothly
          // to avoid a step where the filter ends. Radii in target edge units.
          constexpr Real ring = 1.5, inner = 2, outer = 5;
          const auto original = phi;
          constexpr size_t directions = 16;
          for (auto vertex = old.mesh.getVertex(); vertex; ++vertex)
          {
            const auto x = vertex->getCoordinates();
            Real radius = outer;
            for (const auto& c : close)
              radius = std::min(radius, (x - c).norm() / m_h);
            if (radius >= outer ||
              old.mesh.getRequiredVertices().count(vertex->getIndex()))
              continue;
            Real total = 0;
            size_t count = 0;
            for (size_t j = 0; j < directions; ++j)
            {
              const Real angle = 2 * pi * j / directions;
              const SpatialPoint radial{std::cos(angle), std::sin(angle)};
              auto y = x + ring * m_h * radial;
              y[0] = 1 - std::abs(1 - std::abs(y[0]));
              if (auto sample = locator.locate(y))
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
        }
        auto next = std::make_unique<State>(fit(phi, old.mesh));
        verify(old.mesh, next->mesh);
        restore(next->mesh, old.mesh.getArea(Water));
        for (auto vertex = next->mesh.getVertex(); vertex; ++vertex)
        {
          const auto point = locator.locate(vertex->getCoordinates());
          if (!point)
          {
            Alert::Exception() << "Velocity transfer missed "
                               << vertex->getCoordinates().x() << ", "
                               << vertex->getCoordinates().y() << Alert::Raise;
          }
          auto value = old.velocity(*point);
          const auto& star =
            next->mesh.getConnectivity().getIncidence({0, 2}, vertex->getIndex());
          if (!next->mesh.getRequiredVertices().count(vertex->getIndex()) &&
            point->getPolytope().getAttribute() == Air &&
            std::any_of(star.begin(), star.end(),
              [&](Index j) { return next->mesh.getAttribute(2, j) == Water; }))
          {
            // Extend the continuous water trace into newly wetted regions.
            Real best = std::numeric_limits<Real>::max();
            const auto x = vertex->getCoordinates();
            for (auto face = old.mesh.getFace(); face; ++face)
            {
              if (face->getAttribute() != Interface)
                continue;
              const auto& edge = face->getVertices();
              const auto a = old.mesh.getVertexCoordinates(edge[0]);
              const auto t = old.mesh.getVertexCoordinates(edge[1]) - a;
              const Real r = std::clamp((x - a).dot(t) / t.squaredNorm(), 0., 1.);
              const Real dist = (x - a - r * t).squaredNorm();
              if (dist < best)
              {
                best = dist;
                value = old.velocity(Point(*face, SpatialPoint{r}));
              }
            }
          }
          const auto& dofs = next->space.getDOFs(0, vertex->getIndex());
          for (size_t k = 0; k < next->space.getVectorDimension(); ++k)
            next->velocity[dofs[k]] = value[k];
        }
        for (auto face = next->mesh.getBoundary(); face; ++face)
        {
          const size_t axis = face->getAttribute().value() - Wall;
          for (Index i : face->getVertices())
          {
            const auto& dofs = next->space.getDOFs(0, i);
            next->velocity[dofs[axis]] = 0;
            if (m_flow.noSlipLids && axis == 1)
              next->velocity[dofs[0]] = 0;
          }
        }
        conserve(*next, previous);
        return next;
      }
  };

  void Experiment::run(Real dt, Real end, size_t period) const
  {
    if (!(dt > 0 && end > 0 && period > 0))
      Alert::Exception() << "Positive dt, end time and period required." << Alert::Raise;
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    std::ofstream out("history.csv");
    out << std::setprecision(16)
        << "step,time,dt,vertices,cells,water,air,center,rise,circularity,mode,umax,"
           "kinetic,potential,surface,qmin,min_det,before_det,components,remeshes,"
           "trigger,water_loss,wall,gcl,trace_error,kb,pb,sb,dp,raw_drift,"
           "corrector_dt,excess\n";
    auto state = std::make_unique<State>(initial());
    Real lastEnergy = 0;
    size_t remeshes = 0, last = 0, frame = 0;
    long double elapsed = 0;
    constexpr Real qualityFloor =
      0.18; // Refresh before affine maps become nearly singular.
    constexpr Real roundoff = 64 * std::numeric_limits<Real>::epsilon();
    constexpr size_t intervals = 12; // Output roughly uniform in time.
    for (size_t step = 0;; ++step)
    {
      Flow::Step accepted{};
      Real loss = 0, drift = 0, correction = 0, excess = 0;
      Balance previous;
      if (step)
      {
        const Real target = state->mesh.getArea(Water);
        const auto old = state->velocity;
        accepted =
          m_flow.advance(state->mesh, state->velocity, std::min(dt, end - Real(elapsed)));
        elapsed += accepted.dt;
        drift = state->mesh.getArea(Water) - target;
        restore(state->mesh, target);
        const auto trial = measure(*state);
        if (m_flow.tension > 0 &&
          trial.kinetic + trial.potential + m_flow.tension * trial.length > lastEnergy)
        {
          // If the lagged drift creates energy, include the acceleration
          // in the interface displacement, limited as in the ALE predictor.
          correction = accepted.dt / 2;
          const auto delta = Jacobian(state->velocity) - Jacobian(old);
          for (auto cell = state->mesh.getCell(); cell; ++cell)
          {
            const Point x(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
            constexpr Real maxStrain = 0.4;
            const Real strain = delta(x).norm();
            if (correction * strain > maxStrain)
              correction = maxStrain / strain;
          }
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
            conserve(*state, budget);
          }
        }
      }
      const Real time = Real(elapsed);
      const auto before = quality(state->mesh);
      const auto close = contacts(state->mesh);
      const char* cause = !close.empty() ? "contact"
        : before.first() < qualityFloor  ? "quality"
        : step - last >= period          ? "period"
                                         : nullptr;
      if (step && cause)
      {
        const Real water = state->mesh.getArea(Water);
        previous = measure(*state);
        state = remesh(*state, previous, close);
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
          << correction << ',' << excess << std::endl;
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
    std::cerr << "Expected case n dt end period and PETSc options.\n";
    return EXIT_FAILURE;
  }
  auto ierr = PetscInitialize(&argc, &argv, nullptr, nullptr);
  assert(ierr == PETSC_SUCCESS);
  int result = EXIT_SUCCESS;
  try
  {
    FreeSurface::Experiment(argv[1], std::stoul(argv[2]))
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
