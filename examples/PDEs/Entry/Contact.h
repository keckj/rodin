/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ENTRY_CONTACT_H
#define RODIN_ENTRY_CONTACT_H

#include <fstream>
#include <iomanip>
#include "Grid.h"

namespace Entry
{
  /**
   * @brief Connectivity of unfilled water volumes to exterior gas.
   *
   * ## Architecture
   *
   * Flood unsaturated supports from the upper boundary through open faces.
   * Mark their first full neighbours separately. A wall face or a symmetry
   * face is never itself a gas source. Classify using the pre-kick mass.
   */
  class Contact
  {
    const Grid& m_grid;
    int m_size;
    std::vector<int> m_front;
    std::vector<Real> m_area;
    std::ofstream m_log;
    struct Sum
    {
      Real pressure = 0, full = 0, wet = 0, clip = 0, sealed = 0, tension = 0;
    };
    std::vector<Sum> m_wall;
    std::vector<Real> m_duration;

    public:
      std::vector<unsigned char> gas;

      explicit Contact(const Grid& g)
        : m_grid(g), m_size(g.count - g.stride), m_area(g.count),
          m_wall(2 * g.stride), m_duration(2), gas(g.count)
      {
        if (const char* path = std::getenv("ENTRY_CONTACT"))
        {
          m_log.open(std::string(path) + "/contact.csv");
          m_log << std::setprecision(16) << "t,dt,fullAngle,wetAngle,loadedAngle,minP";
          for (auto k : { "bulk", "wall", "partial", "sealedBulk", "sealedWall", "partialWall" })
            m_log << ',' << k << "Area," << k << "First," << k << "Last," << k << "Void";
          m_log << '\n';
        }
        // Meridian areas in polar rings and the straight continuation.
        const bool cylinder = g.nodes[g.stride - 1].y < -1;
        Real previous = 1;
        for (int j = 0; j < g.layers - 1; ++j)
        {
          const Real s = g.nodes[j * g.stride].y;
          const Real lo = (previous + s) / 2;
          const Real hi = (s + g.nodes[(j + 1) * g.stride].y) / 2;
          for (int i = 0; i < g.stride; ++i)
          {
            const Real left = std::max(0., (i - .5) * g.angle);
            const Real right = std::min((g.stride - 1) * g.angle, (i + .5) * g.angle);
            const Real side = cylinder ? std::max(0., right - std::max(pi / 2, left)) : 0.;
            m_area[j * g.stride + i] = (hi - lo) *
              ((right - left - side) * (hi + lo) / 2 + side);
          }
          previous = s;
        }
      }

      template <class States>
      void classify(const States& water)
      {
        const int stride = m_grid.stride;
        m_front.clear();
        std::fill(gas.begin(), gas.end(), 0);
        const auto visit = [&](int i) {
          if (gas[i])
            return;
          if (water[i].mass < m_grid.nodes[i].volume)
          {
            gas[i] = 1;
            m_front.push_back(i);
          }
          else
            gas[i] = 2;
        };
        for (int i = stride - 1; i < m_grid.count; i += stride)
          visit(i);
        for (int i = m_size; i < m_grid.count; ++i)
        {
          if (water[i].mass == 0)
            visit(i);
        }
        for (size_t j = 0; j < m_front.size(); ++j)
        {
          const int i = m_front[j];
          if (i % stride)
            visit(i - 1);
          if ((i + 1) % stride)
            visit(i + 1);
          if (i >= stride)
            visit(i - stride);
          if (i < m_size)
            visit(i + stride);
        }
      }

      template <class States>
      void observe(const States& water, const std::vector<Real>& p,
                   const std::vector<Real>& extra, Real t, Real dt)
      {
        if (!m_log.is_open() || t + dt <= .6)
          return;
        classify(water);
        struct Range
        {
          Real area = 0, first = pi, last = 0, voidVolume = 0;
          void add(Real a, Real theta, Real opening)
          {
            area += a;
            first = std::min(first, theta);
            last = std::max(last, theta);
            voidVolume += opening;
          }
        };
        Range stats[6];
        Real fullAngle = 0, wetAngle = 0, loaded = 0, minimum = 0;
        const Real degree = 180 / pi;
        const int stride = m_grid.stride;
        // A strictly complementary slack must exceed the solver fraction tolerance.
        constexpr Real tolerance = 2.e-11;
        for (int i = 0; i < m_size; ++i)
        {
          const auto& s = water[i];
          const auto& node = m_grid.nodes[i];
          const bool full = s.mass == node.volume;
          const bool wet = s.mass > 0;
          const Real theta = (i % stride) * m_grid.angle;
          const Real opening = node.volume - s.after;
          const bool clip = wet && p[i] == 0 && opening > tolerance * node.volume;
          minimum = std::min(minimum, p[i] / dt);
          if (clip && !full)
            stats[2].add(m_area[i], theta, opening);
          if (clip && full && i >= stride)
          {
            stats[0].add(m_area[i], theta, opening);
            if (!gas[i])
              stats[3].add(m_area[i], theta, opening);
          }
          if (i >= stride)
            continue;
          if (clip)
          {
            stats[full ? 1 : 5].add(node.normal, theta, opening);
            if (full && !gas[i])
              stats[4].add(node.normal, theta, opening);
          }
          if (full)
            fullAngle = theta;
          if (s.mass >= node.volume / 2)
            wetAngle = theta;
          const Real load = p[i] + extra[i];
          minimum = std::min(minimum, load / dt);
          if (load > 0)
            loaded = theta;
          for (int j = 0; j < 2; ++j)
          {
            const Real span = std::max(0., std::min(t + dt, .8 + .2 * j) -
                                          std::max(t, .6 + .2 * j));
            auto& w = m_wall[j * stride + i];
            w.pressure += span * load / dt;
            w.full += span * full;
            w.wet += span * s.mass / node.volume;
            w.clip += span * clip * full;
            w.sealed += span * clip * full * (!gas[i]);
            w.tension += span * (load < 0);
            if (!i)
              m_duration[j] += span;
          }
        }
        m_log << t + dt << ',' << dt << ',' << fullAngle * degree << ',' << wetAngle * degree
              << ',' << loaded * degree << ',' << minimum;
        for (const auto& a : stats)
        {
          m_log << ',' << a.area << ',' << a.first * degree << ',' << a.last * degree
                << ',' << a.voidVolume;
        }
        m_log << '\n';
      }

      void save()
      {
        if (!m_log.is_open())
          return;
        std::ofstream out(std::string(std::getenv("ENTRY_CONTACT")) + "/wall.csv");
        out << std::setprecision(16)
            << "bin,angle,area,projection,pressure,full,fill,clip,sealedClip,tension\n";
        for (int j = 0; j < 2; ++j)
        {
          for (int i = 0; i < m_grid.stride; ++i)
          {
            const auto& w = m_wall[j * m_grid.stride + i];
            const Real d = m_duration[j];
            out << 4 + j << ',' << i * m_grid.angle * 180 / pi << ',' << m_grid.nodes[i].normal
                << ',' << m_grid.nodes[i].wall << ',' << w.pressure / d << ',' << w.full / d
                << ',' << w.wet / d << ',' << w.clip / d << ',' << w.sealed / d << ','
                << w.tension / d << '\n';
          }
        }
      }
  };
}
#endif
