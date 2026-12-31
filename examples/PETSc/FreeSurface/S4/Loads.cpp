/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include <Kokkos_Core.hpp>

namespace Entry
{
  double chart;
}

#include "../L1/Water.h"

namespace Entry
{
  /**
   * @brief Measure ring loads, occupancy and contact with the angular boundary.
   * @param nodes Water supports after the film projection.
   * @param skin Wall indices.
   * @param rows Graph neighbours in chart order.
   * @param ports Outer faces, including the angular boundary.
   * @param pressure Normal impulse density from the first stage.
   * @param dt Scaled duration of this step.
   * @param v Prescribed velocity of unit magnitude.
   */
  void observe(const std::vector<Node>& nodes, const std::vector<Index>& skin,
    const std::vector<Row>& rows, const std::vector<Port>& ports,
    const std::vector<Real>& pressure, Real dt, Vec v)
  {
    static std::ofstream out("rings.csv");
    static Real time = 0;
    constexpr Index bins = 36; // Same five-degree rings as Z2.
    struct Ring
    {
      Real area, fill, outer, loaded, drag, lift, tensile, edge, peak;
    };
    std::array<Ring, bins> rings{};
    if (time == 0)
    {
      out << "t,ring,area,fill,outer,loaded,drag,lift,tensile,edge,peak,edgeFill,edgeMax,"
             "edgeArea\n"
          << std::setprecision(15);
    }
    time += dt;
    Real edgeFill = 0, edgeMax = 0, edgeArea = 0;
    std::vector<bool> boundary(skin.size());
    for (const auto& p : ports)
    {
      if (p.i < skin.size())
        boundary[p.i] = true;
    }
    for (Index i : skin)
    {
      const auto& a = nodes[i];
      const auto& b = nodes[rows[i].adjacent[5]];
      const Real area = a.wall.norm();
      const Vec n = a.wall / area;
      const Real angle = std::acos(std::clamp(n.dot(v), -1., 1.));
      auto& ring = rings[std::min(bins - 1, Index(angle * bins / pi))];
      Vec impulse = pressure[i] * a.wall;
      if (a.film)
        impulse += a.impulse;
      const Real drag = 4 * impulse.dot(v) / (pi * dt);
      const Real fill = a.water / a.volume;
      ring.area += 2 * area;
      ring.fill += 2 * area * fill;
      ring.outer += 2 * area * b.water / b.volume;
      if (pressure[i] > 0)
        ring.loaded += 2 * area;
      ring.drag += drag;
      ring.lift -= 4 * impulse.z() / (pi * dt);
      if (impulse.dot(n) < 0)
        ring.tensile += drag;
      ring.peak = std::max(ring.peak, fill);
      if (boundary.at(i))
      {
        ring.edge += 4 * impulse.norm() / (pi * dt);
        edgeFill += 2 * area * fill;
        edgeMax = std::max(edgeMax, fill);
        edgeArea += 2 * area;
      }
    }
    for (Index j = 0; j < bins; ++j)
    {
      const auto& r = rings[j];
      if (r.area > 0)
      {
        out << time << ',' << j << ',' << r.area << ',' << r.fill << ',' << r.outer << ','
            << r.loaded << ',' << r.drag << ',' << r.lift << ',' << r.tensile << ','
            << r.edge << ',' << r.peak << ',' << edgeFill << ',' << edgeMax << ','
            << edgeArea << '\n';
      }
    }
  }
}

#include "../S2/Power.h"

int main(int argc, char** argv)
{
  Kokkos::ScopeGuard guard(argc, argv);
  try
  {
    Rodin::Real depth, speed;
    std::string law, stage, method;
    if (!(std::cin >> depth >> Entry::chart >> law >> stage >> method >> speed))
      return 2;
    Entry::Power study("tow", law, stage, method, speed);
    Entry::Water water;
    water.run(std::cin, std::cout, nullptr, -depth, &study);
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return 1;
  }
}
