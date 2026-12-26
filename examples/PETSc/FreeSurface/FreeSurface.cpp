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

      /// @param mesh Triangulation whose walls and material faces are to be labelled.
      static void prepare(MMG::Mesh& mesh)
      {
        auto& incidence = mesh.getConnectivity();
        incidence.compute(1, 2);
        incidence.compute(0, 2);
        incidence.compute(0, 0);
        incidence.compute(2, 2);
        mesh.trace({{{Water, Air}, Interface}});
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
        return fit(phi);
      }

      /// @returns A mesh of the zero contour of @p phi with a distance and curvature size field.
      MMG::Mesh fit(const MMG::RealGridFunction& phi) const
      {
        // Allow subgrid edges at bends and grade to three times h in the bulk.
        const Real hmin = m_h / 4, hmax = 3 * m_h, tolerance = m_h / 40;
        auto mesh = MMG::LevelSetDiscretizer()
                      .split(Water, {Water, Air})
                      .split(Air, {Water, Air})
                      .setBoundaryReference(Interface)
                      .setAngleDetection(false)
                      .setHMin(hmin)
                      .setHMax(hmax)
                      .setHausdorff(tolerance)
                      .discretize(phi);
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

      /// @returns Locations of opposing sheets less than one target cell apart on @p mesh.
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
        constexpr Real opposing = -0.5;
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
            if (e.normal.dot(f.normal) >= opposing)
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

      /// @returns A new state reconstructed from @p old, filtering only near @p close.
      std::unique_ptr<State> remesh(
        const State& old, const std::vector<SpatialPoint>& close) const
      {
        P1 space(old.mesh);
        auto phi = distance(space);
        Location::AABB locator(old.mesh);
        locator.setExhaustiveFallback(true);
        if (!close.empty())
        {
          // A one-cell circular average removes unresolved films of either sign.
          // Sample the original distance throughout the pass.
          const auto original = phi;
          constexpr size_t directions = 16;
          for (auto vertex = old.mesh.getVertex(); vertex; ++vertex)
          {
            const auto x = vertex->getCoordinates();
            const auto near = [&](const auto& c) { return (x - c).norm() < 2 * m_h; };
            if (std::none_of(close.begin(), close.end(), near))
              continue;
            Real total = 0;
            size_t count = 0;
            for (size_t j = 0; j < directions; ++j)
            {
              const Real angle = 2 * pi * j / directions;
              const SpatialPoint radial{std::cos(angle), std::sin(angle)};
              auto y = x + m_h * radial;
              y[0] = 1 - std::abs(1 - std::abs(y[0]));
              if (auto sample = locator.locate(y))
              {
                total += original(*sample);
                ++count;
              }
            }
            if (count)
              phi[vertex->getIndex()] = total / count;
          }
        }
        auto next = std::make_unique<State>(fit(phi));
        for (auto vertex = next->mesh.getVertex(); vertex; ++vertex)
        {
          const auto point = locator.locate(vertex->getCoordinates());
          if (!point)
          {
            Alert::Exception() << "Velocity transfer missed "
                               << vertex->getCoordinates().x() << ", "
                               << vertex->getCoordinates().y() << Alert::Raise;
          }
          const auto value = old.velocity(*point);
          const auto& dofs = next->space.getDOFs(0, vertex->getIndex());
          for (size_t k = 0; k < next->space.getVectorDimension(); ++k)
            next->velocity[dofs[k]] = value[k];
        }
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
           "trigger,water_loss,wall,gcl,trace_error\n";
    auto state = std::make_unique<State>(initial());
    size_t remeshes = 0, last = 0, frame = 0;
    long double elapsed = 0;
    constexpr Real qualityFloor =
      0.18; // Refresh before affine maps become nearly singular.
    constexpr Real roundoff = 64 * std::numeric_limits<Real>::epsilon();
    constexpr size_t intervals = 12; // Output roughly uniform in time.
    for (size_t step = 0;; ++step)
    {
      Flow::Step accepted{};
      Real loss = 0;
      if (step)
      {
        accepted =
          m_flow.advance(state->mesh, state->velocity, std::min(dt, end - Real(elapsed)));
        elapsed += accepted.dt;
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
        state = remesh(*state, close);
        loss = water - state->mesh.getArea(Water);
        last = step;
        ++remeshes;
      }
      const auto& mesh = state->mesh;
      const auto& u = state->velocity;
      const auto after = cause && step ? quality(mesh) : before;
      const auto components =
        mesh.ccl(2, [](const auto&, const auto&) { return true; }, Water);
      Real center = 0, rise = 0, kinetic = 0, potential = 0;
      Real length = 0, mode = 0, maximum = 0;
      const Real water = mesh.getArea(Water), air = mesh.getArea(Air);
      for (auto cell = mesh.getCell(); cell; ++cell)
      {
        const auto material = cell->getAttribute().value();
        const Real rho = m_flow.fluid(material).density;
        const auto& rule = QF::QuadratureFormula::get(2, cell->getGeometry());
        const auto& points = cell->getQuadrature(rule);
        for (size_t j = 0; j < points.getSize(); ++j)
        {
          const auto& x = points.getPoint(j);
          const auto value = u(x);
          const Real weight = rule.getWeight(j) * x.getDistortion();
          if (material == Air)
          {
            center += weight * x.y();
            rise += weight * value.y();
          }
          potential += weight * rho * m_flow.gravity * x.y();
          kinetic += weight * rho * value.squaredNorm() / 2;
        }
      }
      for (auto edge = mesh.getFace(); edge; ++edge)
      {
        if (edge->getAttribute() != Interface)
          continue;
        length += edge->getMeasure();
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
          << ',' << accepted.geometricError << ',' << accepted.interfaceError
          << std::endl;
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
