/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_S5_SECTORS_H
#define RODIN_FREESURFACE_S5_SECTORS_H

#include "../L1/Water.h"

namespace Entry
{
  /**
   * @brief Resolve pressure and film impulses by normal angle from forward horizontal.
   * @param nodes Water states after the accepted step.
   * @param skin Wall supports.
   * @param ports Outer faces, including the angular boundaries.
   * @param pressure Bulk normal impulse per unit area.
   * @param dt Duration in units of R/U.
   */
  inline void sectors(const std::vector<Node>& nodes, const std::vector<Index>& skin,
    const std::vector<Port>& ports, const std::vector<Real>& pressure, Real dt)
  {
    static std::ofstream out("sectors.csv");
    static Real time = 0;
    constexpr Index count = 12; // S4's broad 15 degree bands.
    struct Band
    {
      Real brake, lift, filmBrake, filmLift, area, loaded, wet, peak, edge, magnitude;
    };
    std::array<Band, count> bands{};
    if (time == 0)
    {
      out
        << "t,sector,brake,lift,filmBrake,filmLift,area,loaded,wet,peak,edge,magnitude\n"
        << std::setprecision(16);
    }
    time += dt;
    std::vector<bool> edge(skin.size());
    for (const auto& port : ports)
    {
      if (port.i < skin.size())
        edge[port.i] = true;
    }
    for (Index i : skin)
    {
      const auto& a = nodes[i];
      const Real area = a.wall.norm();
      const Real angle = std::acos(std::clamp(a.wall.x() / area, -1., 1.));
      auto& b = bands[std::min(count - 1, Index(angle * count / pi))];
      Vec impulse = pressure[i] * a.wall;
      if (a.film)
      {
        impulse += a.impulse;
        b.filmBrake += 2 * a.impulse.x();
        b.filmLift -= 2 * a.impulse.z();
      }
      b.brake += 2 * impulse.x();
      b.lift -= 2 * impulse.z();
      b.magnitude += 2 * impulse.norm();
      b.area += 2 * area;
      if (pressure[i] > 0)
        b.loaded += 2 * area;
      const Real fill = a.water / a.volume;
      b.wet += 2 * area * fill;
      b.peak = std::max(b.peak, fill);
      if (edge[i])
        b.edge += 2 * impulse.norm();
    }
    for (Index j = 0; j < count; ++j)
    {
      const auto& b = bands[j];
      out << time << ',' << j << ',' << b.brake << ',' << b.lift << ',' << b.filmBrake
          << ',' << b.filmLift << ',' << b.area << ',' << b.loaded << ',' << b.wet << ','
          << b.peak << ',' << b.edge << ',' << b.magnitude << '\n';
    }
  }
}

#endif
