/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
/**
 * @file Line.h
 * @brief Rodin factors for the tensor mesh of a spherical shell.
 */
#ifndef RODIN_FREESURFACE_L1_LINE_H
#define RODIN_FREESURFACE_L1_LINE_H

#include <Rodin/Types.h>
#include <vector>

namespace Entry
{
  using namespace Rodin;

  /// P1 coordinate factor for tensor product quadrature.
  struct Line
  {
    std::vector<Real> x, mass, stiffness;

    /// @param points Increasing chart coordinates.
    explicit Line(const std::vector<Real>& points);
  };
}

#endif // RODIN_FREESURFACE_L1_LINE_H
