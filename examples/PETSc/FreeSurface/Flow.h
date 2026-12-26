/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_FREESURFACE_FLOW_H
#define RODIN_FREESURFACE_FLOW_H

#include <Rodin/MMG.h>
#include <Rodin/Variational.h>

namespace FreeSurface
{
  using namespace Rodin;
  using Geometry::Attribute;

  constexpr Attribute Water = 1, Air = 2, Interface = 3, Wall = 4;
  // Wall + i labels both walls perpendicular to axis i.

  struct Fluid
  {
    Real density;
    Real viscosity;
  };

  struct Flow
  {
    struct Step
    {
      Real dt, geometricError, interfaceError;
    };

    Fluid water, air;
    Real gravity, tension;
    bool noSlipLids;

    /// @returns The coefficients of the cell with material @p material.
    Fluid fluid(Attribute material) const
    {
      return material == Water ? water : air;
    }

    /**
     * @brief Move the mesh by the extended old velocity and solve the Oseen step.
     * @param mesh Fitted mesh, updated in place.
     * @param velocity Continuous P1 velocity, replaced by the new solution.
     * @param dt Requested time increment.
     * @returns Accepted increment, maximum relative cell measure defect and trace mismatch.
     */
    Step advance(MMG::Mesh& mesh, MMG::VectorGridFunction& velocity, Real dt) const;
  };
}

#endif
