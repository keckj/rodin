/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_S4_WAKE_H
#define RODIN_FREESURFACE_S4_WAKE_H

#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>

namespace Entry
{
  inline std::vector<double> distanceToAxis;

  /**
   * @brief Sample the wake in cylindrical shells behind the rear pole.
   * @param time End of the current step in units of R/U.
   * @param water Final water supports.
   */
  template <class Nodes>
  void wake(double time, const Nodes& water)
  {
    static std::ofstream out("wake.csv");
    // Disjoint radial bins in R. The first is inside the projected disk.
    constexpr double limits[] = {0, 1, 1.5, 2, 3};
    if (time < 2)
      return;
    for (int z = 1; z < 4; ++z)
    {
      for (int j = 0; j < 4; ++j)
      {
        double volume = 0, mass = 0, peak = 0;
        for (size_t i = 0; i < water.size(); ++i)
        {
          const auto& a = water[i];
          if (a.level >= z && a.level < z + 1 && distanceToAxis[i] >= limits[j] &&
            distanceToAxis[i] < limits[j + 1])
          {
            volume += a.volume;
            mass += a.water;
            peak = std::max(peak, a.water / a.volume);
          }
        }
        out << std::setprecision(15) << time << ',' << z << ',' << limits[j] << ','
            << limits[j + 1] << ',' << 2 * volume << ',' << 2 * mass << ',' << peak
            << '\n';
      }
    }
  }
}

#endif
