/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ENTRY_WETTING_H
#define RODIN_ENTRY_WETTING_H

#include "Grid.h"

namespace Entry
{
  /**
   * @brief Signed reaction on liquid touching a curved translating wall.
   *
   * ## Architecture
   *
   * Use a mass-orthogonal projection after transport. Eliminate the single
   * rigid velocity analytically. Accumulate the work and the squared distance
   * to the constraint independently, including partial wall supports.
   */
  struct Turning
  {
    Real J = 0, steep = 0, work = 0, loss = 0, distance = 0, transpose = 0;
    Real gap = 0, wet = 0, half = 0, minimum = 0;

    template <class States>
    void project(const Grid& g, States& water, Real speed, Real inverse, Real dt,
                 const std::vector<Real>& p, std::vector<Real>& extra)
    {
      const bool cylinder = g.nodes[g.stride - 1].y < -1;
      const auto normal = [&](int i) -> Pair2 {
        if (cylinder && i >= g.equator)
          return Pair2(1, 0);
        if (!i || i == g.stride - 1)
          return Pair2(0, i ? -1 : 1);
        return Pair2(std::sin(i * g.angle), std::cos(i * g.angle));
      };
      Real rhs = 0, mass = 0;
      for (int i = 0; i < g.stride; ++i)
      {
        const auto& s = water[i];
        const Pair2 n = normal(i);
        rhs += n[1] * (s.after * speed * n[1] - n.dot(s.momentum));
        mass += s.after * n[1] * n[1];
      }
      J = rhs / (1 + mass * inverse);
      const Real change = J * inverse;
      work = J * (speed - change / 2);
      distance = J * change / 2;
      Real dual = 0, power = 0, deltaK = 0;
      bool connected = true;
      for (int i = 0; i < g.stride; ++i)
      {
        auto& s = water[i];
        extra[i] = 0;
        if (!s.after)
        {
          connected = false;
          continue;
        }
        const Pair2 n = normal(i);
        const Pair2 before = s.momentum / s.after;
        const Real lambda = s.after * ((speed - change) * n[1] - before.dot(n));
        extra[i] = lambda / g.nodes[i].normal;
        minimum = std::min(minimum, (p[i] + extra[i]) / dt);
        if (2 * i > g.equator)
          steep += lambda;
        dual += lambda * (before.dot(n) - speed * n[1]);
        power += before.dot(lambda * n);
        distance += .5 * lambda * (lambda / s.after);
        s.momentum += lambda * n;
        const Pair2 after = s.momentum / s.after;
        gap = std::max(gap, std::abs(n.dot(after) - (speed - change) * n[1]));
        deltaK += .5 * s.after * (after.squaredNorm() - before.squaredNorm());
        if (connected)
          wet = i * g.angle;
        if (s.after >= g.nodes[i].volume / 2)
          half = i * g.angle;
      }
      loss = work - deltaK;
      transpose = power - speed * J - dual;
    }
  };

  /// Limit a conservative correction by half the donor dissipation.
  template <class States>
  Real restore(const Grid& g, States& water, Real dt, Real variance, bool limited)
  {
    const int size = g.count - g.stride;
    for (int i = 0; i < size; ++i)
      water[i].kick.setZero();
    for (const auto& e : g.faces)
    {
      if (e.b >= size)
        continue;
      auto& a = water[e.a];
      auto& b = water[e.b];
      const Real dm = std::min({ std::abs(e.flux) * dt, a.mass, b.mass, a.after, b.after });
      if (!dm)
        continue;
      Pair2 d = (.25 * dm) * (a.u - b.u);
      if (limited)
      {
        const int offset = e.b - e.a;
        const int donor = e.flux > 0 ? e.a : e.b;
        const int back = donor + (e.flux > 0 ? -offset : offset);
        if (back < 0 || back >= size || !water[back].mass ||
            (offset == 1 && back / g.stride != donor / g.stride))
          continue;
        const Pair2 slope = e.flux > 0 ? water[back].u - a.u : b.u - water[back].u;
        d = Pair2::Zero();
        for (int j = 0; j < 2; ++j)
        {
          const Real delta = a.u[j] - b.u[j];
          if (slope[j] * delta > 0)
            d[j] = .5 * dm * std::copysign(std::min(std::abs(slope[j]), std::abs(delta)), delta);
        }
      }
      a.kick += d;
      b.kick -= d;
    }
    Real linear = 0, quadratic = 0;
    for (int i = 0; i < size; ++i)
    {
      const auto& s = water[i];
      if (s.after)
      {
        linear += s.kick.dot(s.momentum) / s.after;
        quadratic += .5 * s.kick.squaredNorm() / s.after;
      }
    }
    Real beta = 1;
    if (linear + quadratic > .5 * variance)
    {
      const Real root = std::sqrt(linear * linear + 2 * quadratic * variance);
      beta = linear > 0 ? variance / (root + linear) : (root - linear) / (2 * quadratic);
    }
    for (int i = 0; i < size; ++i)
      water[i].momentum += beta * water[i].kick;
    return beta * (linear + beta * quadratic);
  }
}
#endif
