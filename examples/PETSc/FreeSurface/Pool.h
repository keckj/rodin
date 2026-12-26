/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_POOL_H
#define RODIN_FREESURFACE_POOL_H

#include "Contour.h"

namespace FreeSurface
{
  using namespace Variational;

  /// Fluid and material coefficients on one fitted triangulation.
  struct DiskState : State
  {
    VectorH1<2, Mesh<Context::Local>> solid;
    Quadratic position, material;
    MMG::VectorGridFunction reference;

    /// @param cells Fitted triangles in material-first order.
    explicit DiskState(MMG::Mesh&& cells)
      : State{std::move(cells)},
        solid(std::integral_constant<size_t, 2>{}, mesh, 2),
        position(solid),
        material(solid),
        reference(space)
    {
      velocity = Zero(2);
      position = Zero(2);
      material = Zero(2);
      reference = Zero(2);
    }
  };

  /**
   * @brief Fitted free surface with sliding cuts at a material boundary.
   *
   * ## Architecture
   *
   * Keep material cells first. Subdivide only the fluid for the flow solve.
   * Carry fitted vertices with the ALE mesh. Use the scalar pullback for
   * sliding intersections. Restore area along the unpinned water normals.
   */
  class Pool
  {
    public:
      /**
       * @param base Disk surrounded by a single mesh of fluid.
       * @param h Nominal material spacing.
       * @param film Unresolved film length.
       * @param level Initial height of the pool.
       * @param floating Prescribe equilibrium immersion instead of a gap.
       * @param ambient No resolved gas velocity outside the water.
       * @param track Refine the exterior along the deformed skin.
       */
      Pool(MMG::Mesh&& base, Real h, Real film, Real level, bool floating, bool ambient,
        bool track);

      /**
       * @param old Last solution, displaced by the ALE step.
       * @param dt Elapsed time in seconds.
       * @param force Force exterior adaptation.
       * @returns Reconstructed mesh and fields.
       */
      std::unique_ptr<DiskState> fit(const DiskState* old, Real dt, bool force);

      Crossings cuts;
      Real height, area, wet, depth, minGap, correction;
      size_t adaptations;

    private:
      MMG::Mesh m_mesh;
      Real m_h, m_film, m_extent;
      SpatialPoint m_lower = {0, 0}, m_upper = {0, 0};
      std::vector<Real> m_phi;
      IndexSet m_skin;
      bool m_ambient, m_track;

      void protect();
      void adapt(bool splitOnly = false);
  };
}

#endif
