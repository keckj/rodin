/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/FreeSurface.cpp
 * @brief Free-surface and two-phase ALE flow on a fitted simplicial mesh.
 *
 * Run in an empty directory with case, even divisions, maximum step, end time,
 * remesh period (0 for automatic only) and optional film width (default one
 * initial spacing). Append 3d to the case for tetrahedra (except bubble).
 * quarter3d uses the two symmetry planes of the drop. crater3d uses case a
 * of Bisighini et al. (ILASS Europe 2010), with divisions per drop diameter
 * and time measured from release a quarter diameter above the pool.
 * For dam, divisions count intervals across the column. In 3D the mesh solve
 * uses the mesh_ PETSc prefix and the flow has fields 0 (velocity) and
 * 1 (pressure). Supply -ksp_error_if_not_converged for both solves.
 */
#include <chrono>
#include <fstream>
#include <iomanip>
#include <numbers>

#include <Rodin/PETSc.h>
#include "Reconstruction.h"

namespace FreeSurface
{
  constexpr Real pi = std::numbers::pi_v<Real>;
  // Martin and Moyce (1952), Tables 2 and 6, 2 1/4 inch base.
  constexpr Real columnWidth = 0.05715;

  struct Drop
  {
    Real side, level, height, radius;

    /// @returns Signed distance to the initial sphere or pool at @p x.
    Real operator()(const Point& x) const
    {
      const Real r = std::hypot(x.x() - side / 2, x.y() - side / 2, x.z() - height);
      return std::min(x.z() - level, r - radius);
    }

    /// @returns Height midway between the sphere and the pool at release.
    Real midgap() const
    {
      return (height - radius + level) / 2;
    }
  };

  constexpr Drop referenceDrop{1, 0.38, 0.74, 0.12};

  /// @returns Fitted mesh of @p name at @p n divisions with size control by @p reconstruction.
  MMG::Mesh initial(StringView name, size_t n, size_t d, bool quarter,
    const Reconstruction& reconstruction, const Drop& drop)
  {
    const Real h = reconstruction.h;
    const bool dam = name == "dam";
    // Leave clearance beyond the last surge station and above the column.
    const size_t width = dam ? 7 : 1;
    const size_t height = dam ? 3 : name == "bubble" ? 2 : 1;
    // Resolve the initial sphere independently of the size field used by MMG.
    const size_t vertical = quarter ? 2 * n : n;
    using Grid = Mesh<Context::Local>;
    MMG::Mesh mesh = d == 2
      ? Grid::UniformGrid(Polytope::Type::Triangle, {width * n + 1, height * n + 1})
      : Grid::UniformGrid(Polytope::Type::Tetrahedron,
          {width * n + 1, n + 1, height * vertical + 1});
    const Real seed = quarter ? drop.side / (2 * n) : h;
    mesh.scale(seed);
    const bool flat = name == "still" || name == "wave";
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      const Point center(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
      const bool water = dam ? center.x() < columnWidth && center(d - 1) < 2 * columnWidth
        : name == "still"    ? center(d - 1) > 0.5
                             : !flat || center(d - 1) < 0.5;
      mesh.setAttribute(cell.key(), water ? Water : Air);
    }
    reconstruction.prepare(mesh);
    if (dam)
    {
      reconstruction.pinInterface(mesh);
      reconstruction.adapt(mesh);
      reconstruction.prepare(mesh);
      return mesh;
    }
    if (name == "wave")
    {
      // Linearly extend a small first-mode displacement to the two lids.
      constexpr Real amplitude = 0.001;
      mesh.displace(VectorFunction(d, [d](const Point& x) {
        auto w = SpatialPoint::Zero(d);
        w[d - 1] = amplitude * std::cos(pi * x.x()) * (1 - std::abs(2 * x(d - 1) - 1));
        return w;
      }));
    }
    if (flat)
      return mesh;

    P1 space(mesh);
    MMG::RealGridFunction phi(space);
    phi = [&](const Point& x) -> Real {
      if (name == "bubble")
        return 0.25 - std::hypot(x.x() - 0.5, x.y() - 0.5);
      // Keep the reference fit reproducible. Even roundoff in the input
      // distances can change MMG's choice of tetrahedra.
      if (d == 3)
        return name == "crater" ? drop(x) : referenceDrop(x);
      return std::min(x.y() - 0.38, std::hypot(x.x() - 0.5, x.y() - 0.74) - 0.12);
    };
    auto fitted = MMG::LevelSetDiscretizer()
                    .split(Water, {Water, Air})
                    .split(Air, {Water, Air})
                    .setBoundaryReference(Interface)
                    .setAngleDetection(d == 3)
                    .setHMin(h / 4)
                    .setHMax(reconstruction.ceiling)
                    .setHausdorff(reconstruction.hausdorff())
                    .discretize(phi);
    reconstruction.prepare(fitted);
    reconstruction.adapt(fitted);
    reconstruction.prepare(fitted);
    if (quarter)
    {
      // Correct only the spherical component for interpolation and fitting
      // errors. Keep the planar pool and both symmetry planes fixed normally.
      for (Index i = 0; i < fitted.getVertexCount(); ++i)
      {
        if (fitted.getVertexCoordinates(i).z() < drop.midgap())
          fitted.setRequiredVertex(i);
      }
      const Real volume = (drop.side * drop.side * drop.level +
        4 * pi * std::pow(drop.radius, 3) / 3) / 4;
      // When one seed interval spans more than two target edges, extend
      // the correction into the adjacent layers to avoid crushing thin cells.
      if (!restore(fitted, volume, 2 * h < seed ? 2 * h : 0))
        Alert::Exception() << "Initial drop volume correction failed." << Alert::Raise;
      fitted.getRequiredVertices().clear();
    }
    return fitted;
  }

  void run(StringView name, size_t n, Real dt, Real end, size_t period, Real contact)
  {
    const size_t d = name.ends_with("3d") ? 3 : 2;
    if (d == 3)
      name.remove_suffix(2);
    const bool crater = d == 3 && name == "crater";
    const bool quarter = crater || (d == 3 && name == "quarter");
    const bool falling = quarter || name == "drop";
    if ((d == 3 && name == "bubble") || !(dt > 0 && end > 0 && contact >= 0) || n < 4 || n % 2 ||
      (name != "still" && name != "wave" && name != "bubble" && !falling &&
        name != "dam"))
    {
      Alert::Exception() << "Expected still, wave, bubble, drop, dam, quarter3d or crater3d,"
                            " even n >= 4, positive dt and end time and nonnegative contact length."
                         << Alert::Raise;
    }
    // Bisighini et al., Tables 1 and 2. Truncate the deep pool at
    // about four diameters. Centre the initial quarter-diameter gap
    // at mid-height so the sampling grid resolves both sheets.
    constexpr Real diameter = 0.0022, impact = 2.4;
    const Drop drop = crater
      ? Drop{8 * diameter, 3.875 * diameter, 4.625 * diameter, diameter / 2}
      : referenceDrop;
    const Flow flow = crater ? Flow{{996, 0.00080}, {0, 0}, 9.81, 0.07122, false}
      : name == "bubble"     ? Flow{{1000, 10}, {100, 1}, 0.98, 24.5, true}
                             : Flow{{1000, 0.001}, {0, 0}, 9.81, falling ? 0.072 : 0, false};
    const Real width = name == "dam" ? columnWidth : drop.side;
    const Real h = (crater ? diameter : width) / n;
    const SpatialPoint centre = d == 2 ? SpatialPoint{width / 2, width / 2}
      : quarter ? SpatialPoint{width / 4, width / 4, width / 2}
                : SpatialPoint{width / 2, width / 2, width / 2};
    Reconstruction reconstruction(flow, h, contact ? contact : h, centre);
    if (crater)
    {
      // Increase the edge length by a third of the distance outside the
      // impact cylinder and half the distance from the free surface.
      reconstruction.ceiling = diameter;
      reconstruction.spacing = [=](const SpatialPoint& p, Real distance) {
        const Real r = std::hypot(p.x() - width / 2, p.y() - width / 2);
        return h + std::max(0., r - diameter) / 3 + distance / 2;
      };
    }
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    std::ofstream out("history.csv");
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << std::setprecision(16)
        << "step,time,dt,vertices,cells,water,air,center,rise,circularity,mode,umax,"
           "kinetic,potential,surface,qmin,min_det,before_det,components,remeshes,"
           "trigger,water_loss,wall,gcl,trace_error,kb,pb,sb,dp,raw_drift,"
           "corrector_dt,excess,patch_cells,scale,flux_error";
    if (name == "dam")
      out << ",front,height";
    if (d == 3)
    {
      out << ",depth,mesh_its,flow_its,mesh_assembly,mesh_solve,assembly,solve,cut,"
             "rebuild,adapt,projection,pinned,coverage,switched";
    }
    out << '\n';
    // Six samples per diameter across the four-diameter quarter tank.
    constexpr size_t samples = 24;
    auto state = std::make_unique<State>(
      initial(name, crater ? samples : n, d, quarter, reconstruction, drop));
    if (crater)
    {
      const Real gap = drop.height - drop.radius - drop.level;
      const Real speed = std::sqrt(impact * impact - 2 * flow.gravity * gap);
      for (Index i = 0; i < state->mesh.getVertexCount(); ++i)
      {
        if (state->mesh.getVertexCoordinates(i).z() > drop.midgap() &&
          Flow::supports(state->mesh, i, Water))
          state->velocity[state->space.getDOFs(0, i)[2]] = -speed;
      }
    }
    const Real target = state->mesh.getMeasure(d, Water);
    Real lastEnergy = 0;
    size_t remeshes = 0, last = 0, frame = 0;
    long double elapsed = 0;
    constexpr Real roundoff = 64 * std::numeric_limits<Real>::epsilon();
    const size_t intervals = d == 3 && falling ? 120 : 12; // Output roughly uniform in time.
    for (size_t step = 0;; ++step)
    {
      Flow::Step accepted{};
      Real loss = 0, drift = 0, correction = 0, excess = 0;
      Balance previous;
      if (step)
      {
        const auto old = state->velocity;
        accepted =
          flow.advance(state->mesh, state->velocity, std::min(dt, end - Real(elapsed)));
        if (d == 3 && !(accepted.dt > roundoff * end))
          Alert::Exception() << "ALE step below time resolution." << Alert::Raise;
        elapsed += accepted.dt;
        drift = state->mesh.getMeasure(d, Water) - target;
        if (!restore(state->mesh, target))
          Alert::Exception() << "Contour correction did not converge." << Alert::Raise;
        auto trial = reconstruction.measure(*state);
        if (flow.tension > 0 &&
          trial.kinetic + trial.potential + flow.tension * trial.length > lastEnergy)
        {
          // Correct the lagged displacement before imposing the energy bound.
          const auto delta = Jacobian(state->velocity) - Jacobian(old);
          correction = strainLimit(state->mesh, delta, accepted.dt / 2);
          state->mesh.displace(correction * (state->velocity - old));
          if (!restore(state->mesh, target))
            Alert::Exception() << "Contour correction did not converge." << Alert::Raise;
          auto budget = reconstruction.measure(*state);
          excess = std::max(0.,
            budget.kinetic + budget.potential + flow.tension * budget.length -
              lastEnergy);
          if (excess > 0)
          {
            budget.kinetic -= excess;
            if (!reconstruction.project(*state, state->mesh, *state, budget))
              Alert::Exception() << "Infeasible energy bound." << Alert::Raise;
          }
        }
      }
      const Real time = Real(elapsed);
      std::vector<SpatialPoint> bad;
      const auto before = quality(state->mesh, &bad);
      const auto cutStart = Clock::now();
      const auto close = reconstruction.contacts(state->mesh, bad);
      const auto cutEnd = Clock::now();
      const char* cause = !step           ? nullptr
        : !close.empty()                  ? "contact"
        : !bad.empty()                    ? "quality"
        : period && step - last >= period ? "period"
                                          : nullptr;
      if (cause)
      {
        const Real water = state->mesh.getMeasure(d, Water);
        previous = reconstruction.measure(*state);
        state = reconstruction.remesh(*state, previous, close, bad);
        loss = water - state->mesh.getMeasure(d, Water);
        last = step;
        ++remeshes;
      }
      const auto built = Clock::now();
      const auto& mesh = state->mesh;
      const auto& u = state->velocity;
      const auto after = cause ? quality(mesh) : before;
      const auto components =
        mesh.ccl(d, [](const auto&, const auto&) { return true; }, Water);
      const auto now = reconstruction.measure(*state);
      const auto& [momentum, kinetic, potential, length, center, rise, flux] = now;
      // Use boundary incidence for the extruded column. Iterative solves
      // can leave displacements of the walls above machine roundoff.
      IndexSet floor, left;
      if (d == 3 && name == "dam")
      {
        for (auto face = mesh.getBoundary(); face; ++face)
        {
          const auto axis = *face->getAttribute() - Wall;
          if (axis != 0 && axis != 2)
            continue;
          for (Index i : face->getVertices())
          {
            if (mesh.getVertexCoordinates(i)[axis] < columnWidth / 2)
              (axis == 0 ? left : floor).insert(i);
          }
        }
      }
      Real depth = 0;
      Real mode = 0, maximum = 0, front = 0, height = 0;
      const Real water = mesh.getMeasure(d, Water), air = mesh.getMeasure(d, Air);
      for (auto edge = mesh.getFace(); edge; ++edge)
      {
        if (edge->getAttribute() != Interface)
          continue;
        // Twice the trapezoidal integral of eta cos(pi x) with respect to x.
        const auto& ids = edge->getVertices();
        const auto x = mesh.getVertexCoordinates(ids[0]),
                   y = mesh.getVertexCoordinates(ids[1]);
        if (d == 3)
        {
          const auto z = mesh.getVertexCoordinates(ids[2]);
          const Real area = std::abs((y - x).cross(z - x).z()) / 2;
          for (Index i : ids)
          {
            const auto p = mesh.getVertexCoordinates(i);
            if (name == "wave" || name == "still")
              mode += (2 * area / 3) * (p.z() - 0.5) * std::cos(pi * p.x());
            if (falling)
              depth = std::max(depth, drop.level - p.z());
            if (floor.count(i))
              front = std::max(front, p.x());
            if (left.count(i))
              height = std::max(height, p.z());
          }
          continue;
        }
        if (name == "dam")
        {
          for (const auto& p : {x, y})
          {
            if (std::abs(p.y()) <= roundoff)
              front = std::max(front, p.x());
            if (std::abs(p.x()) <= roundoff)
              height = std::max(height, p.y());
          }
          continue;
        }
        mode += std::abs(y.x() - x.x()) *
          ((x.y() - 0.5) * std::cos(pi * x.x()) + (y.y() - 0.5) * std::cos(pi * y.x()));
      }
      for (auto vertex = mesh.getVertex(); vertex; ++vertex)
      {
        const Point point(*vertex, Polytope::Traits(Polytope::Type::Point).getVertex(0));
        maximum = std::max(maximum, u(point).norm());
      }
      const Real surface = flow.tension * length;
      const Real sphere = d == 2 ? 2 * std::sqrt(pi * air) : std::cbrt(36 * pi * air * air);
      if (!std::isfinite(kinetic + potential + surface) ||
        !(length > 0 && water > 0 && air > 0))
        Alert::Exception() << "Invalid flow state." << Alert::Raise;
      lastEnergy = kinetic + potential + surface;
      const bool done = end - time <= roundoff * end;
      const bool frameDue = time >= frame * end / intervals;
      if ((name == "bubble" || falling || name == "dam") &&
        (frameDue || done || !close.empty()))
      {
        mesh.save("step-" + std::to_string(step) + ".mesh", IO::FileFormat::MEDIT);
      }
      frame += frameDue;
      const Real wall = std::chrono::duration<Real>(Clock::now() - start).count();
      out << step << ',' << time << ',' << accepted.dt << ',' << mesh.getVertexCount()
          << ',' << mesh.getCellCount() << ',' << water << ',' << air << ','
          << center / air << ',' << rise / air << ',' << sphere / length
          << ',' << mode << ',' << maximum << ',' << kinetic << ',' << potential << ','
          << surface << ',' << after.first() << ',' << after.second() << ','
          << before.second() << ',' << components.getComponents().size() << ','
          << remeshes << ',' << (cause ? cause : "none") << ',' << loss << ',' << wall
          << ',' << accepted.geometricError << ',' << accepted.interfaceError << ','
          << previous.kinetic << ',' << previous.potential << ','
          << previous.length * flow.tension << ','
          << (cause ? (momentum - previous.momentum).norm() : 0) << ',' << drift << ','
          << correction << ',' << excess << ',' << (cause ? state->patchCells : 0) << ','
          << (cause ? state->scale : 0) << ','
          << (cause ? std::abs(flux - previous.flux) : 0);
      if (name == "dam")
        out << ',' << front << ',' << height;
      if (d == 3)
      {
        out << ',' << depth << ',' << accepted.meshIterations << ',' << accepted.iterations
            << ',' << accepted.meshAssembly << ',' << accepted.meshSolve << ','
            << accepted.assembly << ',' << accepted.solve << ','
            << std::chrono::duration<Real>(cutEnd - cutStart).count() << ','
            << std::chrono::duration<Real>(built - cutEnd).count() << ','
            << (cause ? state->adaptTime : 0) << ',' << (cause ? state->projectTime : 0)
            << ',' << (cause ? state->pinned : 0) << ',' << (cause ? state->coverage : 0)
            << ',' << (cause ? state->switched : 0);
      }
      out << std::endl;
      if (done)
        break;
    }
  }
}

int main(int argc, char** argv)
{
  if (PetscInitialize(&argc, &argv, nullptr, nullptr))
    return EXIT_FAILURE;
  int result = EXIT_SUCCESS;
  try
  {
    if (argc < 6)
    {
      Rodin::Alert::Exception()
        << "Expected case n dt end period [contact length]." << Rodin::Alert::Raise;
    }
    const auto contact = argc > 6 && argv[6][0] != '-' ? std::stod(argv[6]) : 0;
    FreeSurface::run(argv[1], std::stoul(argv[2]), std::stod(argv[3]), std::stod(argv[4]),
      std::stoul(argv[5]), contact);
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    result = EXIT_FAILURE;
  }
  return PetscFinalize() ? EXIT_FAILURE : result;
}
