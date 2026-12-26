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

  using Quadratic =
    Variational::GridFunction<Variational::VectorH1<2, Geometry::Mesh<Context::Local>>,
      Math::Vector<Real>>;

  /// Material state on a fixed triangulation. Position and velocity have a linear skin trace.
  struct Rubber
  {
    Fluid material;
    Real shear;
    const MMG::VectorGridFunction& reference;
    Optional<Real> wallStiffness;
    Quadratic& position;
    Quadratic& velocity;
    bool slip;
    Optional<Real> tow;
  };

  struct Flow
  {
    struct Step
    {
      Real dt, geometricError, interfaceError;
      Real viscous, streamline, contactWork, contactEnergy;
      Real fluidPressure, transport, dilation, outflow;
      Real drag, jump;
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
     * @brief Monolithic stage on the old mesh followed by material motion.
     * @param mesh Triangles with independent pressure traces.
     * @param velocity Fluid P1 velocity, replaced by its endpoint value.
     * @param dt Step length.
     * @param body Material labels, coefficients and skin condition. Null selects the fluid-only step.
     * @returns Step diagnostics and work per unit depth.
     */
    Step advance(MMG::Mesh& mesh, MMG::VectorGridFunction& velocity, Real dt,
      const Rubber* body = nullptr) const;
  };
}

#endif
