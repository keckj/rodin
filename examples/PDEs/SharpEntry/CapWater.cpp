/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "../S1/Shell.h"
#include "Power.h"
#include <Kokkos_Core.hpp>

namespace Entry
{
  /**
   * @brief Initialize S2 with a stationary cap and coaxial cylinder in the body frame.
   *
   * The shell origin is one nose radius above the pole. Every ray meets
   * the sphere or the side. The body translates without changing the map.
   * @param axis Angular and radial factors.
   * @param nodes Water supports with the old spherical capacities.
   * @param rows Pressure coefficients.
   * @param edges Internal dual faces.
   * @param ports Outer faces.
   */
  void capGeometry(const std::array<Line, 3>& axis, std::vector<Node>& nodes,
    std::vector<Row>& rows, std::vector<Edge>& edges, std::vector<Port>& ports)
  {
    constexpr Real rim = 44.45 / (2 * 29.64);
    const Real cosine = std::sqrt(1 - rim * rim);
    Shell shell(axis);
    std::vector<Real> radii, capacity(nodes.size()), swept(nodes.size());
    for (const Vec& ray : shell.rays)
      radii.push_back(-ray.z() >= cosine ? 1 : rim / ray.head<2>().norm());
    // Map the initial shape before the first water inventory. No sweep during entry.
    shell.trial(radii, 1, capacity, swept);
    shell.commit();
    for (Index i = 0; i < nodes.size(); ++i)
      nodes[i].volume = capacity[i];
    shell.metrics(nodes, rows, edges, ports);
    Real projection = 0, upper = 0, low = 1, height = 0;
    for (Index i = 0; i < nodes.size(); ++i)
    {
      auto& a = nodes[i];
      a.flat = std::clamp(.5 + a.depth / a.width, 0., 1.);
      a.water = a.volume * a.flat;
      low = std::min(low, a.volume / shell.initial()[i]);
      if (i < shell.plane())
      {
        const auto& d = shell.directions[i];
        a.level = d.z() * (-d.z() >= cosine ? 1 : rim / d.head<2>().norm());
        projection -= 2 * a.wall.z();
        upper += 2 * std::max(a.wall.z(), 0.);
        height = std::max(height, 1 + a.level);
      }
    }
    std::cerr << std::setprecision(15) << "geometry " << nodes.size() << ' '
              << projection / (pi * rim * rim) << ' ' << upper << ' ' << low << ' '
              << height << ' ' << axis[2].x.back() << std::endl;
  }
}

int main(int argc, char** argv)
{
  Kokkos::ScopeGuard guard(argc, argv);
  try
  {
    std::string law;
    Rodin::Real speed;
    if (!(std::cin >> law >> speed))
      return 2;
    Entry::Power study("drop", law, "both", "dual", speed);
    std::ofstream out("trace.csv");
    Entry::Water water;
    water.run(std::cin, out, nullptr, 0, &study);
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return 1;
  }
}
