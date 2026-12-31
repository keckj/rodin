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
      Real wall, fluid, graph, norm, body, gap, slack, carrier, frame, geometry,
        light;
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
        const Real scale =
          (u - start.dot(e.area) - mesh >= 0 ? x : y) * (raw > 0 ? a : c).out;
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
        const Real scale =
          (u >= start.dot(e.area) ? a.water / a.volume : flat) * (raw > 0 ? a.out : 1);
        w.graph += k * p[e.i] * p[e.i];
        w.carrier += p[e.i] * (scale - 1) * u;
        w.frame += p[e.i] * (q - scale * u);
      }
      w.slack -= w.graph;
    }

    Real elevation;
    bool diagnosed = false;
    std::vector<Row> auxiliary;
    std::vector<Real> potential, leftBound, rightBound, portBound;
    std::vector<Vec> old, kick;

    /// Bound the kinetic mobility by a diagonal form on oriented jumps.
    void bound(const Water& s)
    {
      struct Stencil
      {
        std::array<Vec, 6> area;
        Index count = 0;
      };
      std::vector<Stencil> stencil(s.m_nodes.size());
      auto add = [&](Index i, Vec a) {
        auto& row = stencil[i];
        if (s.m_nodes[i].mirror)
          a.y() = 0;
        row.area.at(row.count++) = a;
      };
      for (const auto& e : s.m_edges)
      {
        const Vec a = e.area / std::sqrt(e.stiffness);
        add(e.i, a);
        add(e.j, a);
      }
      for (const auto& p : s.m_ports)
        add(p.i, p.area.normalized() * std::sqrt(s.m_nodes[p.i].volume));
      const auto weight = [&](Index i, const Vec& a) {
        const auto& row = stencil[i];
        Real sum = 0;
        for (Index l = 0; l < row.count; ++l)
          sum += std::abs(row.area[l].dot(a));
        return sum / s.m_nodes[i].volume;
      };
      leftBound.clear();
      rightBound.clear();
      portBound.clear();
      for (const auto& e : s.m_edges)
      {
        const Vec a = e.area * std::sqrt(e.stiffness);
        leftBound.push_back(weight(e.i, a));
        rightBound.push_back(weight(e.j, a));
      }
      for (const auto& p : s.m_ports)
      {
        portBound.push_back(
          weight(p.i, p.area) * p.area.norm() / std::sqrt(s.m_nodes[p.i].volume));
      }
    }

    /**
     * Match the pressure support to the fill residual tolerance. Preserve all
     * transported mass even when a trace is below the pressure resolution.
     */
    static Real fraction(const Node& a)
    {
      constexpr Real tolerance = 1.e-12;
      return a.water > tolerance * a.volume ? a.water / a.volume : 0;
    }

    /// Solve the work-conjugate velocity problem, then remap at fixed recoil.
    Index dual(Water& s, Vec& v, Real z)
    {
      auto& nodes = s.m_nodes;
      auto& rows = s.m_rows;
      auto& p = s.m_pressure;
      const Index n = nodes.size();
      if (auxiliary.empty())
      {
        auxiliary = rows;
        potential.resize(n);
        old.resize(n);
        kick.resize(n);
      }
      if (s.m_body || leftBound.empty())
        bound(s);
      auxiliary.swap(rows);
      std::vector<Index> active;
      for (Index i = 0; i < n; ++i)
      {
        const auto& a = nodes[i];
        old[i] = a.u;
        kick[i].setZero();
        s.m_frame[i] = a.wall;
        auto& r = rows[i];
        r.diag = 0;
        r.interior = false;
        r.lower = 0;
        r.rhs = a.wall.dot(v + shape(s, i)) - std::max(0., a.volume - a.water) / s.m_dt;
        if (pressure && fraction(a) > 0)
          active.push_back(i);
        else
          p[i] = 0;
      }
      Index l = 0;
      for (const auto& e : s.m_edges)
      {
        const auto& a = nodes[e.i];
        const auto& b = nodes[e.j];
        const Real x = fraction(a), y = fraction(b);
        Real k = e.stiffness;
        if (x + y > 0)
        {
          const Real rate = (x * a.u + y * b.u).dot(e.area) / (x + y);
          rows[e.i].rhs -= rate;
          rows[e.j].rhs += rate;
          k = std::max(k, (x * leftBound[l] + y * rightBound[l]) / ((x + y) * (x + y)));
        }
        ++l;
        rows[e.i].diag += k;
        rows[e.j].diag += k;
        rows[e.i].k[2 * e.axis + 1] = rows[e.j].k[2 * e.axis] = k;
      }
      l = 0;
      for (const auto& e : s.m_ports)
      {
        const auto& a = nodes[e.i];
        rows[e.i].rhs -= a.u.dot(e.area);
        if (fraction(a) > 0)
          rows[e.i].diag += portBound[l] * a.volume / a.water;
        ++l;
      }
      Vec recoil = Vec::Zero();
      for (Index i : s.m_skin)
        recoil += p[i] * nodes[i].wall;
      recoil.y() = 0;
      recoil *= s.m_inverse;
      Index iterations = s.relax(active, recoil);
      v -= recoil;
      for (Index i : active)
      {
        const auto& a = nodes[i];
        w.gap += p[i] * std::max(0., a.volume - a.water) / s.m_dt;
        w.slack += p[i] * (rows[i].rhs - a.wall.dot(recoil));
      }
      for (const auto& e : s.m_edges)
      {
        const Real jump = p[e.i] - p[e.j];
        if (!jump)
          continue;
        const auto& a = nodes[e.i];
        const auto& b = nodes[e.j];
        const Real x = fraction(a), y = fraction(b);
        const Vec impulse = jump / (x + y) * e.area;
        kick[e.i] += x * impulse;
        kick[e.j] += y * impulse;
        w.graph += rows[e.i].k[2 * e.axis + 1] * jump * jump;
      }
      l = 0;
      for (const auto& e : s.m_ports)
      {
        const auto& a = nodes[e.i];
        kick[e.i] += p[e.i] * e.area;
        // Replay the rejected E2 quotient without adding it to the ledger.
        if (method == "probe" && a.water > 0 && !diagnosed)
        {
          const Real oldK = portBound[l] * a.volume / a.water;
          if (!std::isfinite(oldK * p[e.i] * p[e.i]))
          {
            std::cerr << "port " << e.i << " mass " << a.water << " volume " << a.volume
                      << " coefficient " << portBound[l] << " ratio " << oldK
                      << " pressure " << p[e.i] << std::endl;
            diagnosed = true;
          }
        }
        if (p[e.i] != 0)
          w.graph += portBound[l] * a.volume / a.water * p[e.i] * p[e.i];
        ++l;
      }
      w.slack -= w.graph;
      for (Index i = 0; i < n; ++i)
      {
        if (nodes[i].mirror)
          kick[i].y() = 0;
        if (fraction(nodes[i]) > 0)
          nodes[i].u += kick[i] / nodes[i].water;
      }
      // A second scalar multiplier limits phase transfer only. Its flux
      // carries donor momentum and generates no additional wall load.
      auxiliary.swap(rows);
      potential.swap(p);
      const Real inverse = s.m_inverse, cavitation = s.m_cavitation;
      s.m_inverse = 0;
      s.m_cavitation = 0;
      iterations += s.project(v, z);
      s.m_inverse = inverse;
      s.m_cavitation = cavitation;
      potential.swap(p);
      for (Index i = 0; i < n; ++i)
      {
        nodes[i].u = old[i];
        nodes[i].impulse = kick[i];
      }
      return iterations;
    }

    public:
      /// Work delivered to the water by the implicit solid.
      Real pressureCorrection, filmTransfer, filmMotion;

      Power(std::string mode, std::string law, std::string stage, std::string solver,
        Real speed)
        : motion(mode),
          method(solver),
          pressure(stage != "film")
      {
        film = stage != "pressure";
        midpoint = method == "original";
        supported = law == "vent";
        tension = law == "on" ? std::numeric_limits<Real>::infinity()
          : law == "bound"    ? 99000 / (rho * speed * speed)
                              : 0;
      }

      Vec translation(Real t, Real dt, Vec v) const override
      {
        if (motion == "oscillate")
        {
          return Vec(
            0, 0, .1 * (std::cos(2 * pi * (t + dt)) - std::cos(2 * pi * t)) / dt);
        }
        if (motion == "stretch")
          return Vec::Zero();
        if (motion == "prewet")
          return Vec(0, 0, t + dt / 2 < .1 ? 0 : .5);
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
        pressureCorrection = filmTransfer = filmMotion = 0;
        elevation = z;
        const bool corrected = (method == "dual" || method == "probe") && !s.m_still;
        const Index count = corrected ? dual(s, v, z) : s.project(v, z);
        if (!pressure)
        {
          if (s.m_inverse)
          {
            Alert::Exception() << "Film isolation requires prescribed motion."
                               << Alert::Raise;
          }
          for (auto& a : s.m_nodes)
            a.impulse.setZero();
          std::fill(s.m_pressure.begin(), s.m_pressure.end(), 0);
          return count;
        }
        if (!corrected)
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
          if (!a.water || a.impulse.isZero(0))
            continue;
          const Real norm = a.impulse.squaredNorm() / (2 * a.water);
          w.norm += norm;
          w.fluid += a.impulse.dot(a.u) + norm;
          if (a.water < a.volume / 2)
            w.light += norm;
        }
        return count;
      }

      Real record(std::ostream& out, Water& s, Vec start, Vec end, Real fluid,
        Real mixing) const override
      {
        Real wall = filmTransfer, norm = filmMotion, load = 0, pull = 0;
        for (Index i : s.m_skin)
        {
          const auto& a = s.m_nodes[i];
          Vec impulse = s.m_pressure[i] * a.wall;
          if (film && a.film)
          {
            wall += a.impulse.dot((start + end) / 2);
            if (!s.m_body || !s.m_body->split())
              wall += a.impulse.dot(shape(s, i));
            norm +=
              a.impulse.squaredNorm() / (2 * a.water) + a.impulse.dot(start - end) / 2;
            impulse += a.impulse;
          }
          load += impulse.norm();
          pull += std::min(0., impulse.dot(a.wall.normalized()));
        }
        const Real accepted = w.wall + pressureCorrection;
        const Real defect = w.wall - w.fluid -
          (w.graph - w.norm + w.body + w.gap + w.slack + w.carrier + w.frame +
            w.geometry);
        if (!std::isfinite(defect + w.graph + w.norm + wall + fluid + norm))
          Alert::Exception() << "Nonfinite pressure or film work." << Alert::Raise;
        for (Real x : {accepted, w.fluid, accepted - w.fluid, wall, fluid, wall - fluid,
               mixing, w.graph, w.norm, w.body, w.gap, w.slack, w.carrier, w.frame,
               w.geometry, defect, w.light, load, pull, norm, wall - fluid - norm,
               (accepted + wall) / s.m_dt, (w.fluid + fluid) / s.m_dt})
          out << ',' << 2 * x;
        return 2 * load;
      }
  };
}
#endif
