/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "Cover.h"
#include "Traction.h"
#include "WetPatch.h"
#include <iostream>

int main()
{
  using namespace FreeSurface;
  const auto check = [](const char* name, Real actual, Real expected) {
    // All fixtures are of order one in solver units. Allow accumulation roundoff.
    constexpr Real tolerance = 1.e-12;
    if (!(std::abs(actual - expected) < tolerance))
    {
      Alert::Exception() << name << " expected " << expected << ", got " << actual
                         << Alert::Raise;
    }
    std::cout << name << " " << actual << '\n';
  };
  const Tri face{0, 2, 1}, water{0, 1, 2};
  const std::vector<Tri> skin{face};
  Field X(3, 3);
  X << 0, 1, 0, 1, 1, 2, 0, 0, 0;
  Vector m = Vector::Ones(3);
  std::array<Vector, 3> inverse{m, m, m};
  inverse[1][0] = 0;
  Cover dry("cloth", 170);
  dry.prepare(X, skin, m, inverse);
  check("dry mass", m.sum() - 3, 0.5 * 0.170 / (density * radius));
  check("dry mobility", inverse[0][2] * m[2], 1);
  check("symmetry", inverse[1][0], 0);
  Cover shape("bulge", 2);
  check("slope", shape.height(Vec::UnitX()), .002 / radius);
  Tensor F = Tensor::Identity();
  for (Index j = 0; j < 3; ++j)
    F(2, j) = shape.height(Vec::Unit(j));
  check("volume ratio", F.determinant(), 1);

  m.setOnes();
  inverse = {m, m, m};
  const Vec bary = Vec::Ones() / 3;
  const Trace cut{water, face, bary, bary, -Vec::UnitZ(), 0};
  const Vector impulse = Vector::Ones(1);
  Field V = Field::Zero(3, 3);
  V.row(0).setConstant(2);
  V.row(2).setConstant(-1);
  Cover pickup("pickup", .6);
  pickup.prepare(X, skin, m, inverse);
  const Real dm = .3 / (density * radius);
  check("capacity", pickup.remaining(), dm);
  check("no load", pickup.accept({cut}, -impulse, m, inverse, V), 0);
  const Real loss = pickup.accept({cut}, impulse, m, inverse, V);
  check("pickup mass", m.sum(), 3 + dm);
  check("reservoir", pickup.remaining(), 0);
  check("capture loss", loss, 2.5 * dm * 3 / (3 + dm));
  check("momentum", (V * m - Vec(6, 0, -3)).norm(), 0);
  check("single uptake", pickup.accept({cut}, impulse, m, inverse, V), 0);
  check("pickup mobility", inverse[2][1] * m[1], 1);

  Cover knit("knit", 225);
  knit.prepare(X, skin, m, inverse);
  Field r = Field::Zero(3, 3);
  check("slack energy", knit.stretch(X, 1.04 * X, r), 0);
  check("slack force", r.norm(), 0);
  const Field Y = 1.5 * X;
  const Real stiffness = 225 / (shear * radius);
  const Real energy = 0.5 * stiffness * .45 * .45;
  check("energy", knit.stretch(X, Y, r), energy);
  check("secant work", ((Y - X).cwiseProduct(r)).sum(), energy);
  check("resultant", r.rowwise().sum().norm(), 0);
  r.setZero();
  knit.stretch(Y, Y, r);
  check("equal stretch derivative", X.cwiseProduct(r).sum(), stiffness * .45);

  Basin pool(1, Vec(-2, 0, -2), Vec(2, 3, 2), 0, false);
  pool.surface = {water};
  pool.x = {X.col(0), X.col(1), X.col(2)};
  pool.mass = Vector::Ones(3);
  pool.velocity = Field::Zero(3, 3);
  pool.trace = {cut};
  pool.end = X;
  pool.interval = 1;
  V.setZero();
  V.row(0).setConstant(2);
  m.setOnes();
  inverse = {m, m, m};
  const Real dt = .1;
  const Vec applied = Traction{.04, 0}.apply(pool, {water}, impulse, m, inverse, V, dt);
  check("plate drag", -applied.x(), .5 * .04 * rho * 4 * .5 * dt);
  check("plate balance", (V * m + pool.velocity * pool.mass - Vec(6, 0, 0)).norm(), 0);

  Body body;
  body.skin = skin;
  pool.solid = &body;
  Field Z = X;
  Z.row(2) << .004, .003, .004;
  Cover film("bridge", 1);
  film.prepare(X, skin, m, inverse);
  pool.bridge = film.bridge();
  const auto patch = [&]() { return WetPatch(pool, Z, dt, Suction::Bound); };
  check("dry face", patch().size(), 0);
  film.accept({cut}, impulse, m, inverse, V);
  const auto wet = patch();
  check("wet rear face", wet.size(), 1);
  check("opening limit", wet.lower(0), -99000 / shear * dt * .5);
  Z(2, 1) = .005;
  check("forward face", patch().size(), 0);
  Z(2, 1) = .003;
  Z.row(2).array() += .05;
  check("broken bridge", patch().size(), 0);
}
