/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_S2_POWER_H
#define RODIN_FREESURFACE_S2_POWER_H
#include "../L1/Water.h"

namespace Entry
{
  /**
   * @brief Stage work in pressure projection, advection and film attachment.
   *
   * ## Architecture
   *
   * The original update is retained as a control. Each velocity change
   * uses the water mass at the instant of the corresponding kick.
   */
  class Power final : public Study
  {
    std::string motion, method;
    bool pressure;
    struct Work
    {
      Real wall, fluid, graph, norm, body, gap, slack, carrier, frame, geometry, light;
    };
    Work w;

    static Vec shape(const Water& s, Index i)
    {
      if (s.m_body && i < s.m_body->speed.size())
        return s.m_body->speed[i];
      return Vec::Zero();
    }

    /// Reconstruct the original flux and work on both sides of the pressure solve.
    void diagnose(const Water& s, const Vec& start, const Vec& end)
    {
      const auto& p = s.m_pressure;
      const Vec b = start - end;
      const Real dt = s.m_dt;
      for (Index i = 0; i < p.size(); ++i)
      {
        const auto& a = s.m_nodes[i];
        const Real cap = s.m_body ? s.m_body->capacity[i] : a.volume;
        w.gap += p[i] * (a.volume - a.water) / dt;
        w.geometry += p[i] * (cap - a.volume) / dt;
        w.slack += p[i] * (s.m_rows[i].rhs - s.m_frame[i].dot(b));
      }
      for (Index i : s.m_skin)
      {
        const Vec t = p[i] * s.m_nodes[i].wall;
        w.geometry += t.dot(shape(s, i));
        w.frame += t.dot(end);
      }
      for (const auto& e : s.m_edges)
      {
        const Real jump = p[e.i] - p[e.j];
        if (!jump)
          continue;
        const auto& a = s.m_nodes[e.i];
        const auto& c = s.m_nodes[e.j];
        const Real x = a.water / a.volume, y = c.water / c.volume;
        const Real u = x + y > 0 ? (x * a.u + y * c.u).dot(e.area) / (x + y) : 0;
        const Real mesh = s.m_body && e.axis == 2 ? s.m_body->swept[e.i] : 0;
        const Real q = e.flux - jump * e.stiffness;
        const Real raw = q - e.coverage * b.dot(e.area);
        const Real scale = (u - start.dot(e.area) - mesh >= 0 ? x : y) *
          (raw > 0 ? a : c).out;
        w.carrier += jump * (scale - 1) * u;
        w.geometry -= jump * scale * mesh;
        w.frame += jump * (q - scale * (u - mesh));
        w.graph += jump * jump * e.stiffness;
      }
      for (const auto& e : s.m_ports)
      {
        const auto& a = s.m_nodes[e.i];
        const Real k = e.area.squaredNorm() / a.volume;
        const Real q = e.flux - k * p[e.i];
        const Real u = a.u.dot(e.area);
        const Real raw = q - e.coverage * b.dot(e.area);
        const Real flat = std::clamp(.5 + (a.depth + 1 - elevation) / a.width, 0., 1.);
        const Real scale = (u >= start.dot(e.area) ? a.water / a.volume : flat) *
          (raw > 0 ? a.out : 1);
        w.graph += k * p[e.i] * p[e.i];
        w.carrier += p[e.i] * (scale - 1) * u;
        w.frame += p[e.i] * (q - scale * u);
      }
      w.slack -= w.graph;
    }

    Real elevation;

    public:
      Power(std::string mode, std::string law, std::string stage, std::string solver,
        Real speed)
        : motion(mode), method(solver), pressure(stage != "film")
      {
        film = stage != "pressure";
        midpoint = method == "original";
        supported = law == "vent";
        tension = law == "on" ? std::numeric_limits<Real>::infinity() :
          law == "bound" ? 99000 / (rho * speed * speed) : 0;
      }

      Vec translation(Real t, Real dt, Vec v) const override
      {
        if (motion == "oscillate")
          return Vec(0, 0, .1 * (std::cos(2 * pi * (t + dt)) - std::cos(2 * pi * t)) / dt);
        if (motion == "stretch")
          return Vec::Zero();
        if (motion == "withdraw")
          return Vec(0, 0, .5);
        if (motion == "brake")
          return Vec(0, 0, t + dt / 2 - 1);
        return v;
      }

      Index project(Water& s, Vec& v, Real z) override
      {
        const Vec start = v;
        w = {};
        elevation = z;
        const Index count = s.project(v, z);
        if (!pressure)
        {
          if (s.m_inverse)
            Alert::Exception() << "Film isolation requires prescribed motion." << Alert::Raise;
          for (auto& a : s.m_nodes)
            a.impulse.setZero();
          std::fill(s.m_pressure.begin(), s.m_pressure.end(), 0);
          return count;
        }
        diagnose(s, start, v);
        for (Index i : s.m_skin)
        {
          const Vec t = s.m_pressure[i] * s.m_nodes[i].wall;
          w.wall += t.dot((start + v) / 2 + shape(s, i));
          w.body += t.dot(start - v) / 2;
        }
        for (auto& a : s.m_nodes)
        {
          if (a.mirror)
            a.impulse.y() = 0;
          if (!a.water)
            continue;
          const Real norm = a.impulse.squaredNorm() / (2 * a.water);
          w.norm += norm;
          w.fluid += a.impulse.dot(a.u) + norm;
          if (a.water < a.volume / 2)
            w.light += norm;
        }
        return count;
      }

      void record(std::ostream& out, Water& s, Vec start, Vec end, Real fluid,
        Real mixing) const override
      {
        Real wall = 0, norm = 0, load = 0, pull = 0;
        for (Index i : s.m_skin)
        {
          const auto& a = s.m_nodes[i];
          Vec impulse = s.m_pressure[i] * a.wall;
          if (film && a.film)
          {
            wall += a.impulse.dot((start + end) / 2 + shape(s, i));
            norm += a.impulse.squaredNorm() / (2 * a.water) +
              a.impulse.dot(start - end) / 2;
            impulse += a.impulse;
          }
          load += impulse.norm();
          pull += std::min(0., impulse.dot(a.wall.normalized()));
        }
        const Real defect = w.wall - w.fluid -
          (w.graph - w.norm + w.body + w.gap + w.slack + w.carrier + w.frame + w.geometry);
        for (Real x : {w.wall, w.fluid, w.wall - w.fluid, wall, fluid, wall - fluid,
          mixing, w.graph, w.norm, w.body, w.gap, w.slack, w.carrier, w.frame,
          w.geometry, defect, w.light, load, pull, norm, wall - fluid - norm,
          (w.wall + wall) / s.m_dt, (w.fluid + fluid) / s.m_dt})
          out << ',' << 2 * x;
      }
  };
}
#endif
