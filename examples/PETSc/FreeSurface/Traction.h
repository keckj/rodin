/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_TRACTION_H
#define RODIN_FREESURFACE_TRACTION_H

#include "Entry.h"

namespace FreeSurface
{
  /// @brief Optional split tangential impulse at the accepted loaded witnesses.
  struct Traction
  {
    Real quadratic = 0, proportional = 0;

    explicit operator bool() const
    {
      return quadratic > 0 || proportional > 0;
    }

    /**
     * @returns Impulse on the material. The old surface @p faces gives
     * the correspondence to the renumbered water faces after transfer.
     */
    Vec apply(Basin& pool, const std::vector<Tri>& faces, const Vector& normal,
      const Vector& mass, const std::array<Vector, 3>& inverse, Field& velocity,
      Real step) const;
  };
}

#endif
