/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ENTRY_GRID_H
#define RODIN_ENTRY_GRID_H

#include <numbers>
#include <vector>
#include <Rodin/Types.h>
#include <Eigen/Core>

namespace Entry
{
  using namespace Rodin;
  using Pair2 = Eigen::Vector2d;
  constexpr Real pi = std::numbers::pi;

  struct Support
  {
    Real volume = 0, wall = 0, normal = 0;
    Real y = 0, wet = 0;
  };

  struct Face
  {
    int a, b;
    Pair2 area;
    Real length, stiffness;
    Real fraction = 0, mobility = 0, flux = 0;
  };

  /**
   * @brief Pressure space in polar coordinates about the translating centre.
   *
   * ## Architecture
   *
   * A uniform logical triangulation carries Rodin P1. Each right triangle
   * integrates the two metric coefficients over its half of each dual face.
   * The two legs give a five-point stiffness after assembly. Dual volumes
   * and oriented areas use the same physical coordinate intervals.
   */
  struct Grid
  {
    int equator, stride, layers, count;
    Real angle;
    std::vector<Support> nodes;
    std::vector<Face> faces;

    /**
     * @param n Number of intervals from pole to equator.
     * @param h First interval in normal distance.
     * @param outer Outer radius in body radii.
     * @param cylinder Continue the nose with a vertical cylinder.
     * @param growth Geometric increment in normal pitch.
     */
    Grid(int n, Real h, Real outer, bool cylinder, Real growth);
  };
}
#endif
