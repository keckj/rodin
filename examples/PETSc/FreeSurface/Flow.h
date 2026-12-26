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
                      Outlet = 9, Contact = 10;
  // Wall + i labels both walls perpendicular to axis i.

  struct Fluid
  {
    Real density;
    Real viscosity;
  };

  using Quadratic =
    Variational::GridFunction<Variational::VectorH1<2, Geometry::Mesh<Context::Local>>,
      Math::Vector<Real>>;

  /// A fitted fluid vertex on a background edge at fraction r from i to j.
  struct Intersection
  {
    Index i, j;
    Real r;
    bool skin;
  };

  using Crossings = IndexMap<Intersection>;

  /// @returns Step up to @p dt keeping the Frobenius norm of the displacement gradient below one.
  template <class Field>
  Real strainLimit(const MMG::Mesh& mesh, const Field& gradient, Real dt)
  {
    constexpr Real maxStrain = 0.4;
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      const Geometry::Point x(
        *cell, Geometry::Polytope::Traits(cell->getGeometry()).getCentroid());
      const Real strain = gradient(x).norm();
      if (dt * strain > maxStrain)
        dt = maxStrain / strain;
    }
    return dt;
  }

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
    static constexpr Real variance = 4; ///< Within-cell weight on the variance of F.
    Optional<std::array<Real, 2>>
      preload; ///< Hydrostatic reference level and open lid elevation.
    bool rigid; ///< A single vertical velocity, free or prescribed.
    const Crossings* cuts = nullptr; ///< Water entry with a sliding contact line.
    std::ostream* trace = nullptr; ///< Wetted skin and free surface at the fluid stage.
    Real spacing = 0; ///< Material spacing near a moving contact line.
  };

  struct Flow
  {
    struct Step
    {
      Real dt, geometricError, interfaceError;
      Real viscous, streamline, contactWork, contactEnergy;
      Real fluidPressure, transport, dilation, outflow;
      Real drag, jump, lift, transient, gravityWork, tensionWork;
      size_t iterations;
      Math::SpatialPoint wall{0, 0}, capillary{0, 0}, convection{0, 0}, sweep{0, 0};
      bool retry = false; ///< No state change. Repeat with the returned smaller step.
    };

    Fluid water, air; ///< {0, 0} for air gives ambient traction.
    Real gravity, tension;
    bool noSlipLids;

    /// @returns The coefficients for the fluid @p material.
    Fluid fluid(Attribute material) const
    {
      if (material != Water && material != Air)
        Alert::Exception() << "Unknown fluid " << material << Alert::Raise;
      return material == Water ? water : air;
    }

    /// @returns Whether vertex @p i of @p mesh supports a P1 field on @p phase.
    static bool supports(const MMG::Mesh& mesh, Index i, Attribute phase)
    {
      const auto d = mesh.getSpaceDimension();
      const auto& star = mesh.getConnectivity().getIncidence({0, d}, i);
      return std::ranges::any_of(
        star, [&](Index j) { return mesh.getAttribute(d, j) == phase; });
    }

    /**
     * @brief Fluid stage on the predicted mesh or coupled stage before material motion.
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
