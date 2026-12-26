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

  constexpr Attribute Water = 1, Air = 2, Interface = 3, Wall = 4, Solid = 7, Skin = 8,
                      Outlet = 9;
  // Wall + i labels both walls perpendicular to axis i.

  struct Fluid
  {
    Real density;
    Real viscosity;
  };

  /// Incompressible material, advected reference coordinates and integration parameters.
  struct Rubber
  {
    Fluid material;
    Real shear;
    const MMG::VectorGridFunction& reference;
    Optional<Real> wallStiffness;
    Real theta, areaPenalty;

    /// @returns Area penalty modulus for the unresolved elementwise volume change.
    Real bulk() const
    {
      return areaPenalty * shear;
    }
  };

  struct Flow
  {
    struct Step
    {
      Real dt, geometricError, interfaceError;
      Real viscous, pressureWork, streamline, contactWork, contactEnergy;
      Real fluidPressure, transport, dilation, outflow, timeLoss;
      size_t iterations;
    };

    Fluid water, air;
    Real gravity, tension;
    bool noSlipLids;

    /// @returns The coefficients for the fluid @p material.
    Fluid fluid(Attribute material) const
    {
      if (material != Water && material != Air)
        Alert::Exception() << "Unknown fluid " << material << Alert::Raise;
      return material == Water ? water : air;
    }

    /**
     * @brief Move the mesh by the extended old velocity and solve the Oseen step.
     * @param mesh Fitted mesh, updated in place.
     * @param velocity Continuous P1 velocity, replaced by the new solution.
     * @param dt Requested time increment.
     * @returns Accepted increment, maximum relative cell measure defect and trace mismatch.
     */
    Step advance(MMG::Mesh& mesh, MMG::VectorGridFunction& velocity, Real dt) const
    {
      return advance(mesh, velocity, dt, nullptr);
    }

    /**
     * @brief Monolithic stage on the old mesh followed by material motion.
     * @param mesh Triangles with independent pressure traces.
     * @param velocity Shared nodal velocity, replaced by its endpoint value.
     * @param dt Step length.
     * @param body Material labels, coefficients and time rule. Null selects the fluid-only step.
     * @returns Step diagnostics and work per unit depth.
     */
    Step advance(MMG::Mesh& mesh, MMG::VectorGridFunction& velocity, Real dt,
      const Rubber* body) const;
  };
}

#endif
