/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/Withdrawal.cpp
 * @brief Small prescribed-motion and connectivity checks for the entry example.
 *
 * Run in an empty directory with arguments plate or sphere, and sealed or
 * bound. The ring case supplies known compression around a tensile patch
 * next to the reflection plane, then opens a path to the atmosphere.
 */
#include "Impact.h"
#include "WetPatch.h"
#include <iostream>
#include <iomanip>

int main(int argc, char** argv)
{
  using namespace FreeSurface;
  if (argc != 3)
    return EXIT_FAILURE;
  const StringView shape = argv[1], rule = argv[2];
  const bool sphere = shape == "sphere";
  if ((!sphere && shape != "plate" && shape != "ring") ||
    (rule != "bound" && rule != "sealed"))
    return EXIT_FAILURE;
  // Resolve a half-width of 0.6 R with three equal elements. Use an
  // initially tangent lower spherical cap or a plate on the same grid.
  constexpr Index half = 3;
  constexpr Real pitch = 0.2, extent = 3;
  Basin pool(pitch, {-extent, 0, -extent}, {extent, extent, extent}, 0, false);
  pool.height = false;
  pool.g = 0;
  Body body;
  Field X(3, (2 * half + 1) * (half + 1));
  for (Index i = 0; i <= 2 * half; ++i)
  {
    for (Index j = 0; j <= half; ++j)
    {
      const Index p = i * (half + 1) + j, q = p + half + 1;
      const Real x = (Real(i) - half) * pitch, y = j * pitch;
      X.col(p) = Vec(x, y, sphere ? 1 - std::sqrt(1 - x * x - y * y) : 0);
      if (i < 2 * half && j < half)
      {
        body.skin.push_back({p, q + 1, q});
        body.skin.push_back({p, p + 1, q + 1});
      }
    }
  }
  pool.solid = &body;
  constexpr Real seconds = 100.e-6; // Match the native film interval.
  const Real dt = seconds * wave / radius;
  const auto mode = rule == "bound" ? Suction::Bound : Suction::Sealed;
  if (shape == "ring")
  {
    WetPatch patch(pool, X, dt, mode);
    pool.trace.clear();
    patch.seed();
    const Index n = patch.size();
    if (!n)
      return EXIT_FAILURE;
    // Everywhere except the origin apply a positive cut at the witness.
    // The test uses artificial loads to isolate connectivity from pressure.
    Vector lambda = Vector::Zero(2 * n);
    Index inside = 0;
    for (Index i = 0; i < n; ++i)
    {
      const Trace a = pool.trace[i];
      Vec point = Vec::Zero();
      for (Index j = 0; j < 3; ++j)
        point += a.hat[j] * pool.x[a.water[j]];
      if (point.norm() <= pitch)
      {
        lambda[i] = patch.lower(i) / 2;
        ++inside;
      }
      else
        lambda[n + i] = -patch.lower(i);
      pool.trace.push_back(a);
    }
    if (!inside || patch.release(lambda))
      return EXIT_FAILURE;
    lambda.tail(n).setZero();
    const bool repeat = patch.release(lambda);
    std::cout << "origin rows " << inside << " released " << n - patch.size() << '\n';
    return repeat == (mode == Suction::Sealed) &&
        patch.size() == (repeat ? n - inside : n)
      ? EXIT_SUCCESS
      : EXIT_FAILURE;
  }
  // With the sphere, enter by 0.04 R before reversing the translation.
  const Index entering = sphere ? 2 : 0;
  const Vec centre(0, 0, sphere ? 1 : 0);
  Field V = Field::Zero(3, X.cols());
  constexpr Real travel = 0.02; // Per interval, in radii.
  constexpr Real roundoff = 1.e-10; // Accumulation allowance in scaled units.
  for (Index k = 0; k <= entering; ++k)
  {
    const bool lift = k == entering;
    const Vec displacement(0, 0, lift ? travel : -travel);
    Impact water(pool, dt);
    water.start = X;
    water.arms = X.colwise() + displacement / 2;
    for (auto& d : water.diagonal)
      d = Vector::Zero(X.cols());
    Vec load;
    water.material = [&](const Field& impulse) -> Field {
      load = impulse.rowwise().sum();
      return X.colwise() + displacement;
    };
    const Vec before = pool.velocity * pool.mass;
    const Vec reaction =
      water.solve(centre, V, 0, false, lift ? mode : Suction::Off);
    const Vec balance = pool.velocity * pool.mass - before + reaction - water.support;
    const Real error = std::hypot(balance.x(), balance.z());
    const Real mismatch = (reaction - load).norm();
    std::cout << std::setprecision(16) << k << ' ' << reaction.transpose() << ' '
              << mismatch << ' ' << error << ' ' << water.work << '\n';
    if (mismatch > roundoff || error > roundoff)
      return EXIT_FAILURE;
    if (lift && (mode == Suction::Bound ? reaction.z() >= 0 : reaction.z() < -roundoff))
      return EXIT_FAILURE;
    X = pool.end;
  }
  return EXIT_SUCCESS;
}
