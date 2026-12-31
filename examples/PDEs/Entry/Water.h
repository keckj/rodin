/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ENTRY_WATER_H
#define RODIN_ENTRY_WATER_H

#include <iostream>
#include "Projection.h"
#include "Contact.h"
#include "Wetting.h"

namespace Entry
{
  constexpr Real radius = .02223, density = 1000, gravity = 9.81;
  constexpr Real body = .578 / (density * radius * radius * radius);

  struct State
  {
    Pair2 u = Pair2::Zero(), kick = Pair2::Zero(), momentum = Pair2::Zero();
    Real mass = 0, after = 0, outgoing = 0, exposure = 0;
    int incident[4], degree = 0;
  };

  /**
   * @brief Translated liquid with unilateral pressure and conservative remap.
   *
   * ## Architecture
   *
   * Predict gravity, assemble face velocity and pressure mobility, constrain
   * volume with recoil, kick through the transpose, then mix donor momenta.
   * Check the open-system balances before accepting the next state.
   */
  class Water
  {
    Grid m_grid;
    Projection m_projection;
    std::vector<State> m_water;
    std::vector<Real> m_gap;
    Real m_g, m_inverse, m_velocity, m_depth, m_previous;
    int m_size;
    std::string m_mode;

    Real fill(int i) const
    {
      return m_water[i].mass / m_grid.nodes[i].volume;
    }

    bool vent(int i) const
    {
      // The cylinder ends at an open edge. The upper sphere pole is closed.
      if ((i + 1) % m_grid.stride == 0 && m_grid.nodes[m_grid.stride - 1].y < -1)
        return true;
      return i < m_grid.stride && ((m_mode == "vent" && i >= m_grid.equator) ||
                                  (m_mode == "release" && 2 * i >= m_grid.equator));
    }

    Real weight(const Face& e) const
    {
      const Real a = fill(e.a), b = fill(e.b);
      return a + b > 0 ? a / (a + b) : 0.5;
    }

    // Weighted Young inequality for the Gram matrix at this support.
    Real bound(int i, const Face& e, Real w) const
    {
      const auto& s = m_water[i];
      if (!s.mass)
        return 0;
      Real sum = 0;
      for (int j = 0; j < s.degree; ++j)
      {
        const auto& f = m_grid.faces[s.incident[j]];
        const Real b = f.a == i ? weight(f) : 1 - weight(f);
        sum += b * std::abs(e.area.dot(f.area)) * f.length;
      }
      return w * sum / (e.length * s.mass);
    }

    static Real kinetic(const State& s)
    {
      return 0.5 * s.mass * s.u.squaredNorm();
    }

    public:
      Water(int n, Real h, Real outer, bool cylinder, Real growth, Real speed,
            bool free, const std::string& mode)
        : m_grid(n, h, outer, cylinder, growth), m_projection(m_grid),
          m_water(m_grid.count), m_gap(m_grid.count), m_g(gravity * radius / (speed * speed)),
          m_inverse(free ? 1 / body : 0), m_velocity((mode == "rest" || mode == "wetrest") ? 0 : 1),
          m_depth((mode == "rest" || mode == "wetrest") ? 1 : 0), m_previous(1), m_size(m_grid.count - m_grid.stride),
          m_mode(mode)
      {
        for (int i = 0; i < m_grid.count; ++i)
        {
          const auto& node = m_grid.nodes[i];
          m_water[i].mass = (mode == "rest" || mode == "wetrest") ?
            (i % m_grid.stride <= n ? node.volume : 0) : node.wet;
        }
        // Forward projection of the incident speed, continued over one radius.
        if (mode == "stress")
        {
          Real s = 1;
          int layer = 0;
          for (int i = 0; i < m_grid.count; ++i)
          {
            if (i == layer * m_grid.stride)
            {
              s = m_grid.nodes[i].y;
              ++layer;
            }
            const Real c = std::max(0., m_grid.nodes[i].y) / s;
            m_water[i].exposure = c * c * std::exp(-2 * (s - 1));
          }
        }
        int j = 0;
        for (const auto& e : m_grid.faces)
        {
          for (int i : { e.a, e.b })
          {
            auto& s = m_water[i];
            s.incident[s.degree++] = j;
          }
          ++j;
        }
        std::cerr << "nodes " << m_grid.count << " radial " << m_grid.layers << " angle "
                  << m_grid.angle << " h " << h << std::endl;
      }

      void run(Real step, Real end)
      {
        std::cout << "t,dt,V,depth,J,steep,air,removed,cutEnergy,portMass,portEnergy,"
                     "massError,momentumError,transpose,projection,projectionError,mixing,"
                     "mixError,energyError,gravityWork,wallWork,farWork,K,umax,pmax,"
                     "contactAngle,residual,iterations,retries,wetVolume,wetGas,slack,clipping,"
                     "mobility,headWork,headPower,pressureNorm,capacityResidual,closure,turnJ,turnWork,turnLoss,turnGap,wetArc,halfArc,wallMin,restore,surfaceRows\n";
        const auto& node = m_grid.nodes;
        auto& p = m_projection.p;
        const int count = m_grid.count;
        Real time = 0;
        Contact contactLog(m_grid);
        const bool wetted = m_mode == "wetted" || m_mode == "wetrest" || m_mode == "wetdry";
        std::vector<Real> extra(m_grid.stride);
        std::vector<Real> debit(m_size);
        std::vector<unsigned char> signedRow(m_size);
        // Limit advective face volume and total donor expenditure separately.
        constexpr Real courant = .46, reserve = .98, minimumStep = 1.e-10;
        while (time < end - 1.e-13)
        {
          Real dt = std::min(step, end - time);
          Real V = 0, gas = 0, initialK = 0, workG = 0;
          int retries = 0, surfaceRows = 0;
          Real wetGas = 0, airHead = 0;
          for (;;)
          {
            if (dt < minimumStep)
              Alert::Exception() << "Time step exhausted at " << time << Alert::Raise;
            initialK = workG = gas = 0;
            if (m_mode == "air")
            {
              for (int i = 0; i < m_grid.equator; ++i)
              {
                gas += 0.5 * 1.2 / density * m_velocity * m_velocity * node[i].wall *
                       (1 - fill(i)) * dt;
              }
            }
            wetGas = 0;
            if (m_mode == "stress")
            {
              airHead = 0.5 * 1.2 / density * m_velocity * m_velocity * dt;
              for (int i = 0; i < m_grid.equator; ++i)
              {
                const Real load = airHead * m_water[i].exposure * node[i].wall;
                wetGas += load * fill(i);
                gas += load * (1 - fill(i));
              }
            }
            V = m_velocity + (m_inverse ? m_g * dt - (gas + wetGas) * m_inverse : 0);
            for (int i = 0; i < count; ++i)
            {
              auto& s = m_water[i];
              s.outgoing = 0;
              s.kick.setZero();
              if (i >= m_size)
              {
                // Reservoir data at the outer shell in the laboratory frame.
                const Real head = std::max(0., node[i].y - 1 + m_depth);
                s.mass = head > 0 ? node[i].volume : 0;
                p[i] = 0;
              }
              else
              {
                initialK += kinetic(s);

                p[i] *= dt / m_previous;
              }
              m_gap[i] = vent(i) ? node[i].volume : node[i].volume - s.mass;
            }
            m_previous = dt;
            Real cfl = 0;
            for (auto& e : m_grid.faces)
            {
              if (e.a >= m_size || (!m_water[e.a].mass && !m_water[e.b].mass))
              {
                e.flux = e.fraction = 0;
                e.mobility = e.b >= m_size ? 0 : e.stiffness;
                continue;
              }
              const Real w = weight(e);
              const Pair2 u = w * m_water[e.a].u + (1 - w) * m_water[e.b].u;
              const bool port = e.b >= m_size;
              const Real f = (port ? 0 : e.area.dot(u)) - e.area[1] * V;
              const int donor = f > 0 ? e.a : e.b;
              e.fraction = fill(donor);
              // A partial wall volume cannot drain out through its free surface.
              if (wetted && e.a < m_grid.stride && e.b == e.a + m_grid.stride &&
                  f > 0 && m_gap[e.a] > 0 && m_gap[e.b] > 0)
                e.fraction = 0;
              e.flux = f * e.fraction;
              m_water[donor].outgoing += std::abs(f);
              if (port)
              {
                e.mobility = 0;
                continue;
              }
              e.mobility = std::max(e.stiffness, bound(e.a, e, w) + bound(e.b, e, 1 - w));
              // Use the same hydrostatic pressure difference for the force and
              // capacity predictors. Taper twice since mobility scales as 1/fill.
              const Real wet = std::min(fill(e.a), fill(e.b));
              const Real head = wet * wet * m_g * dt * (node[e.a].y - node[e.b].y) -
                wet * wet * airHead * (m_water[e.a].exposure - m_water[e.b].exposure);
              e.flux -= e.mobility * head;
              m_water[e.a].kick -= w * head * e.area;
              m_water[e.b].kick -= (1 - w) * head * e.area;
            }
            for (int i = 0; i < m_size; ++i)
            {
              auto& s = m_water[i];
              if (s.mass)
                cfl = std::max(cfl, dt * s.outgoing / node[i].volume);
              s.outgoing = 0;
            }
            if (cfl > courant)
            {
              dt *= .9 * courant / cfl;
              ++retries;
              continue;
            }
            if (m_mode == "attached")
            {
              contactLog.classify(m_water);
              for (int i = 0; i < m_size; ++i)
                signedRow[i] = m_gap[i] == 0 && !contactLog.gas[i];
            }
            surfaceRows = 0;
            if (wetted)
            {
              for (int i = 0; i < m_size; ++i)
                signedRow[i] = m_gap[i] == 0;
            }
            // Re-evaluate the carrier when recoil reverses flow onto a dry donor.
            // Each pass can only disable faces, leaving the full pressure pair intact.
            for (;;)
            {
              if (wetted)
              {
                // Inactive multipliers must be feasible even on an iteration
                // whose warm start already satisfies the volume tolerance.
                for (int i = 0; i < m_size; ++i)
                {
                  if (!signedRow[i])
                    p[i] = std::max(0., p[i]);
                }
              }
              m_projection.solve(m_gap, dt, m_inverse, signedRow);
              bool rebuild = false;
              for (auto& e : m_grid.faces)
              {
                if (!e.fraction || (m_water[e.a].mass && m_water[e.b].mass))
                  continue;
                const Real flow = e.flux + e.mobility * (p[e.a] - p[e.b]) +
                                  e.fraction * e.area[1] * m_inverse * m_projection.impulse;
                if (flow && !m_water[flow > 0 ? e.a : e.b].mass)
                {
                  e.fraction = 0;
                  e.flux = 0;
                  rebuild = true;
                }
              }
              if (wetted && !rebuild)
              {
                // A free surface may retreat. Do not feed a signed row from
                // liquid that is absent or would overdraw a partial support.
                const auto rate = [&](const Face& e) {
                  return e.flux + e.mobility * (p[e.a] - p[e.b]) +
                         e.fraction * e.area[1] * m_inverse * m_projection.impulse;
                };
                std::fill(debit.begin(), debit.end(), 0);
                for (const auto& e : m_grid.faces)
                {
                  const Real q = rate(e);
                  const int donor = q > 0 ? e.a : e.b;
                  if (donor < m_size)
                    debit[donor] += dt * std::abs(q);
                }
                for (const auto& e : m_grid.faces)
                {
                  const Real q = rate(e);
                  const int donor = q > 0 ? e.a : e.b, to = q > 0 ? e.b : e.a;
                  if (q && to < m_size && donor < m_size && signedRow[to] && p[to] < 0 &&
                      m_gap[donor] && debit[donor] > reserve * m_water[donor].mass)
                  {
                    signedRow[to] = 0;
                    ++surfaceRows;
                    rebuild = true;
                  }
                }
              }
              if (!rebuild)
                break;
            }
            Real ratio = 0;
            for (auto& e : m_grid.faces)
            {
              if (e.a >= m_size)
                continue;
              e.flux += e.mobility * (p[e.a] - p[e.b]) +
                        e.fraction * e.area[1] * m_inverse * m_projection.impulse;
              const int donor = e.flux > 0 ? e.a : e.b;
              m_water[donor].outgoing += std::abs(e.flux) * dt;
            }
            for (int i = 0; i < m_size; ++i)
            {
              const auto& s = m_water[i];
              if (s.mass)
                ratio = std::max(ratio, s.outgoing / s.mass);
              else if (s.outgoing > 0)
                Alert::Exception() << "Dry donor " << i << " " << s.outgoing << Alert::Raise;
            }
            if (ratio <= reserve)
              break;
            dt *= .9 * reserve / ratio;
            ++retries;
          }
          const Real J = m_projection.impulse, recoil = J * m_inverse;
          Real slack = 0, clipping = 0, mobility = 0, headWork = 0, headPower = 0;
          Real capacityResidual = 0;
          for (int i = 0; i < m_size; ++i)
          {
            slack += p[i] * m_gap[i] / dt;
            auto& s = m_water[i];
            if (i % m_grid.stride == 0 || i % m_grid.stride == m_grid.stride - 1)
              s.kick[0] = 0;
            if (s.mass)
            {
              workG += s.u.dot(s.kick) + .5 * s.kick.squaredNorm() / s.mass;
            }
          }
          // Independent expansion of pressure loss from the capacity rows.
          for (const auto& e : m_grid.faces)
          {
            if (e.a >= m_size)
              continue;
            const auto& a = m_water[e.a];
            const auto& b = m_water[e.b];
            const Real z = p[e.a] - p[e.b], w = weight(e);
            const Real wet = std::min(fill(e.a), fill(e.b));
            const Real h = wet * wet * (m_g * dt * (node[e.a].y - node[e.b].y) -
                                         airHead * (a.exposure - b.exposure));
            const Real f = (e.b < m_size ? e.area.dot(w * a.u + (1 - w) * b.u) : 0) -
                           e.area[1] * (V - recoil);
            if (e.b < m_size)
            {
              if (a.mass)
                headPower += z * w * e.area.dot(a.kick) / a.mass;
              if (b.mass)
                headPower += z * (1 - w) * e.area.dot(b.kick) / b.mass;
            }
            clipping += z * (1 - e.fraction) * f;
            mobility += e.mobility * z * z;
            headWork += e.mobility * z * h;
            capacityResidual += z * e.flux;
          }
          capacityResidual += slack;
          for (int i = 0; i < m_size; ++i)
          {
            auto& s = m_water[i];
            if (s.mass)
              s.u += s.kick / s.mass;
            s.kick.setZero();
          }
          Real steep = 0, contact = 0, peak = 0;
          for (int i = 0; i < m_grid.stride; ++i)
          {
            if (i * 2 > m_grid.equator)
              steep += p[i] * node[i].normal;
            if (p[i] > 0)
              contact = m_grid.angle * i;
            peak = std::max(peak, p[i] / dt);
          }
          const Real wall = J * (V - recoil / 2);
          Real dual = 0, norm = 0, power = 0, kickK = 0;
          for (const auto& e : m_grid.faces)
          {
            if (e.a >= m_size)
              continue;
            const Real w = weight(e);
            auto& a = m_water[e.a];
            auto& b = m_water[e.b];
            if (e.b >= m_size)
            {
              dual -= p[e.a] * V * e.area[1];
              continue;
            }
            const Pair2 load = (p[e.a] - p[e.b]) * e.area;
            a.kick += w * load;
            b.kick += (1 - w) * load;
            Pair2 u = w * a.u + (1 - w) * b.u;
            u[1] -= V;
            dual += (p[e.a] - p[e.b]) * e.area.dot(u);
          }
          Real momentum = 0, deltaMass = 0;
          for (int i = 0; i < count; ++i)
          {
            auto& s = m_water[i];

            if (i < m_size)
              momentum -= s.mass * s.u[1];
            if (s.mass)
            {
              if (i % m_grid.stride == 0 || i % m_grid.stride == m_grid.stride - 1)
                s.kick[0] = 0;
              power += s.u.dot(s.kick);
              norm += .5 * s.kick.squaredNorm() / s.mass;
              momentum -= s.kick[1];
              s.u += s.kick / s.mass;
              kickK += kinetic(s);
            }
            if (i >= m_size)
              s.u.setZero();
            s.after = s.mass;
            s.momentum = s.mass * s.u;
          }
          const Real transpose = power - J * V - dual;
          const Real loss = wall - (kickK - initialK - workG);
          const Real projected = -dual - J * recoil / 2 - norm;
          Real port = 0, portK = 0, portP = 0;
          for (const auto& e : m_grid.faces)
          {
            if (e.a >= m_size)
              continue;
            auto& a = m_water[e.a];
            auto& b = m_water[e.b];
            const Real dm = e.flux * dt;
            const Pair2 u = dm > 0 ? a.u : b.u;
            a.after -= dm;
            b.after += dm;
            a.momentum -= dm * u;
            b.momentum += dm * u;
            if (e.b >= m_size)
            {
              port -= dm;
              portK -= .5 * dm * u.squaredNorm();
              portP -= dm * u[1];
            }
          }
          Real variance = 0, finalK = 0, umax = 0, volume = 0, cut = 0, cutK = 0;
          for (int i = 0; i < m_size; ++i)
          {
            auto& s = m_water[i];
            if (!s.after)
              continue;
            const Pair2 updated = s.momentum / s.after;
            variance += .5 * (s.mass - s.outgoing) * (s.u - updated).squaredNorm();
            for (int j = 0; j < s.degree; ++j)
            {
              const auto& e = m_grid.faces[s.incident[j]];
              const Real dm = (i == e.a ? -1 : 1) * dt * e.flux;
              if (dm > 0)
              {
                const Pair2& from = m_water[i == e.a ? e.b : e.a].u;
                variance += .5 * dm * (from - updated).squaredNorm();
              }
            }
          }
          const Real restored = m_mode == "centred" ? restore(m_grid, m_water, dt, variance) : 0;
          variance -= restored;
          Turning turn;
          if (wetted)
          {
            turn.project(m_grid, m_water, V - recoil, m_inverse, dt, p, extra);
            contact = 0;
            for (int i = 0; i < m_grid.stride; ++i)
            {
              if (p[i] + extra[i] > 0)
                contact = m_grid.angle * i;
              peak = std::max(peak, (p[i] + extra[i]) / dt);
            }
            momentum -= turn.J;
          }
          contactLog.observe(m_water, p, extra, time, dt);
          for (int i = 0; i < m_size; ++i)
          {
            auto& s = m_water[i];
            const Real old = s.mass;
            s.mass = s.after;
            if (!s.mass)
            {
              s.u.setZero();
              deltaMass -= old;
              continue;
            }
            s.u = s.momentum / s.mass;
            if (i % m_grid.stride == 0 || i % m_grid.stride == m_grid.stride - 1)
            {
              variance += .5 * s.mass * s.u[0] * s.u[0];
              s.u[0] = 0;
            }
            // Suppress roundoff tails before forming reciprocal masses.
            // Account for their complete mass, momentum and energy as outflow.
            const Real dry = m_mode == "wetdry" ? 1.e-12 : std::numeric_limits<Real>::epsilon() / 100;
            if ((s.mass > 0 && fill(i) < dry && !p[i]) || vent(i) || (m_mode == "jet" && i < m_grid.stride &&
                            2 * i > m_grid.equator && fill(i) < .1 && !p[i] &&
                            s.u[1] < V))
            {
              cut += s.mass;
              cutK += kinetic(s);
              momentum += s.mass * s.u[1];
              s.u.setZero();
              s.mass = 0;
            }
            if (s.mass < 0 || fill(i) > 1 + 1.e-9 || !s.u.allFinite())
            {
              Alert::Exception() << "Invalid mass or velocity at " << i << " old=" << old
                                 << " after=" << s.mass << " fill=" << fill(i) << " p="
                                 << p[i] << " u=" << s.u.transpose() << Alert::Raise;
            }
            // Keep the solved saturation, removing only the algebraic residual.
            if (signedRow[i] || p[i] > 0 || s.mass > node[i].volume)
              s.mass = node[i].volume;
            deltaMass += s.mass - old;
            momentum += s.mass * s.u[1];
            volume += s.mass;
            finalK += kinetic(s);
            umax = std::max(umax, s.u.norm());
          }
          const Real mixing = kickK + portK - cutK - finalK + turn.work - turn.loss;
          const Real residual = initialK + workG + wall + portK - cutK -
                                finalK - projected - variance + turn.work - turn.distance;
          m_velocity = V - recoil - m_inverse * turn.J;
          m_depth += m_velocity * dt;
          time += dt;
          const Real closure = loss - (slack + mobility - norm + J * recoil / 2 -
            clipping - headWork - headPower - capacityResidual);
          std::cout << time << ',' << dt << ',' << m_velocity << ',' << m_depth << ','
                    << J + wetGas + turn.J << ',' << steep + turn.steep << ',' << gas << ',' << cut << ',' << cutK << ','
                    << port << ',' << portK << ',' << deltaMass - port + cut << ','
                    << momentum - portP << ',' << transpose + turn.transpose << ',' << loss + turn.loss << ','
                    << loss - projected + turn.loss - turn.distance << ',' << mixing << ',' << mixing - variance << ','
                    << residual << ',' << workG << ',' << wall + turn.work << ',' << 0 << ','
                    << finalK << ',' << umax << ',' << peak << ',' << contact << ','
                    << m_projection.error << ',' << m_projection.iterations << ','
                    << retries << ',' << volume << ',' << wetGas << ',' << slack << ','
                    << clipping << ',' << mobility << ',' << headWork << ',' << headPower
                    << ',' << norm << ',' << capacityResidual << ',' << closure
                    << ',' << turn.J << ',' << turn.work << ',' << turn.loss << ',' << turn.gap
                    << ',' << turn.wet << ',' << turn.half << ',' << turn.minimum << ','
                    << restored << ',' << surfaceRows << std::endl;
        }
        contactLog.save();
      }
  };
}
#endif
