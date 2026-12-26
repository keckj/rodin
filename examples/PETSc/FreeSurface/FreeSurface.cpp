/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/FreeSurface.cpp
 * @brief Free-surface and two-phase ALE flow on a fitted triangular mesh.
 *
 * Run in an empty directory with case, even divisions, maximum step, end time,
 * remesh period (0 for automatic only) and optional film width (default one
 * initial spacing). For dam, divisions count intervals across the column.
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

  /// @returns Fitted mesh of @p name at @p n divisions with size control by @p reconstruction.
  MMG::Mesh initial(StringView name, size_t n, const Reconstruction& reconstruction)
  {
    const Real h = reconstruction.h;
    const bool dam = name == "dam";
    // Leave clearance beyond the last surge station and above the column.
    const size_t width = dam ? 7 : 1;
    const size_t height = dam ? 3 : name == "bubble" ? 2 : 1;
    MMG::Mesh mesh = Mesh<Context::Local>::UniformGrid(
      Polytope::Type::Triangle, {width * n + 1, height * n + 1});
    mesh.scale(h);
    const bool flat = name == "still" || name == "wave";
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      const Point center(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
      const bool water = dam ? center.x() < columnWidth && center.y() < 2 * columnWidth
        : name == "still"    ? center.y() > 0.5
                             : !flat || center.y() < 0.5;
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
      mesh.displace(VectorFunction(2, [](const Point& x) -> SpatialPoint {
        return {0, amplitude * std::cos(pi * x.x()) * (1 - std::abs(2 * x.y() - 1))};
      }));
    }
    if (flat)
      return mesh;

    P1 space(mesh);
    MMG::RealGridFunction phi(space);
    phi = [&](const Point& x) -> Real {
      if (name == "bubble")
        return 0.25 - std::hypot(x.x() - 0.5, x.y() - 0.5);
      return std::min(x.y() - 0.38, std::hypot(x.x() - 0.5, x.y() - 0.74) - 0.12);
    };
    auto fitted = MMG::LevelSetDiscretizer()
                    .split(Water, {Water, Air})
                    .split(Air, {Water, Air})
                    .setBoundaryReference(Interface)
                    .setAngleDetection(false)
                    .setHMin(h / 4)
                    .setHMax(3 * h)
                    .setHausdorff(h / 40)
                    .discretize(phi);
    reconstruction.prepare(fitted);
    reconstruction.adapt(fitted);
    reconstruction.prepare(fitted);
    return fitted;
  }

  void run(StringView name, size_t n, Real dt, Real end, size_t period, Real contact)
  {
    if (!(dt > 0 && end > 0 && contact >= 0) || n < 4 || n % 2 ||
      (name != "still" && name != "wave" && name != "bubble" && name != "drop" &&
        name != "dam"))
    {
      Alert::Exception() << "Expected still, wave, bubble, drop or dam, even n >= 4,"
                            " positive dt and end time and nonnegative contact length."
                         << Alert::Raise;
    }
    const Flow flow = name == "bubble"
      ? Flow{{1000, 10}, {100, 1}, 0.98, 24.5, true}
      : Flow{{1000, 0.001}, {0, 0}, 9.81, name == "drop" ? 0.072 : 0, false};
    const Real width = name == "dam" ? columnWidth : 1.;
    const Real h = width / n;
    const Reconstruction reconstruction(
      flow, h, contact ? contact : h, SpatialPoint{width / 2, width / 2});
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
    out << '\n';
    auto state = std::make_unique<State>(initial(name, n, reconstruction));
    const Real target = state->mesh.getArea(Water);
    Real lastEnergy = 0;
    size_t remeshes = 0, last = 0, frame = 0;
    long double elapsed = 0;
    constexpr Real roundoff = 64 * std::numeric_limits<Real>::epsilon();
    constexpr size_t intervals = 12; // Output roughly uniform in time.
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
        elapsed += accepted.dt;
        drift = state->mesh.getArea(Water) - target;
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
      const auto close = reconstruction.contacts(state->mesh, bad);
      const char* cause = !step           ? nullptr
        : !close.empty()                  ? "contact"
        : !bad.empty()                    ? "quality"
        : period && step - last >= period ? "period"
                                          : nullptr;
      if (cause)
      {
        const Real water = state->mesh.getArea(Water);
        previous = reconstruction.measure(*state);
        state = reconstruction.remesh(*state, previous, close, bad);
        loss = water - state->mesh.getArea(Water);
        last = step;
        ++remeshes;
      }
      const auto& mesh = state->mesh;
      const auto& u = state->velocity;
      const auto after = cause ? quality(mesh) : before;
      const auto components =
        mesh.ccl(2, [](const auto&, const auto&) { return true; }, Water);
      const auto now = reconstruction.measure(*state);
      const auto& [momentum, kinetic, potential, length, center, rise, flux] = now;
      Real mode = 0, maximum = 0, front = 0, height = 0;
      const Real water = mesh.getArea(Water), air = mesh.getArea(Air);
      for (auto edge = mesh.getFace(); edge; ++edge)
      {
        if (edge->getAttribute() != Interface)
          continue;
        // Twice the trapezoidal integral of eta cos(pi x) with respect to x.
        const auto& ids = edge->getVertices();
        const auto x = mesh.getVertexCoordinates(ids[0]),
                   y = mesh.getVertexCoordinates(ids[1]);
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
      if (!std::isfinite(kinetic + potential + surface) ||
        !(length > 0 && water > 0 && air > 0))
        Alert::Exception() << "Invalid flow state." << Alert::Raise;
      lastEnergy = kinetic + potential + surface;
      const bool done = end - time <= roundoff * end;
      const bool frameDue = time >= frame * end / intervals;
      if ((name == "bubble" || name == "drop" || name == "dam") &&
        (frameDue || done || !close.empty()))
      {
        mesh.save("step-" + std::to_string(step) + ".mesh", IO::FileFormat::MEDIT);
      }
      frame += frameDue;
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
          << previous.length * flow.tension << ','
          << (cause ? (momentum - previous.momentum).norm() : 0) << ',' << drift << ','
          << correction << ',' << excess << ',' << (cause ? state->patchCells : 0) << ','
          << (cause ? state->scale : 0) << ','
          << (cause ? std::abs(flux - previous.flux) : 0);
      if (name == "dam")
        out << ',' << front << ',' << height;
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
