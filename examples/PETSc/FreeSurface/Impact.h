/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_IMPACT_H
#define RODIN_FREESURFACE_IMPACT_H

#include <Eigen/SparseCholesky>
#include "Entry.h"

namespace FreeSurface
{
  /**
   * @brief Water response to nodal normal impulses.
   *
   * ## Architecture
   *
   * Diffuse, then project the predicted velocity by a stabilized pressure
   * impulse. Eliminate pressure once to obtain the water mobility on the
   * contact nodes. Back substitute only after matching material velocity.
   */
  class Impact
  {
    public:
      /// Assemble the water response on @p pool for step @p dt.
      Impact(Basin& pool, Real dt);

      /// @returns Water normal velocity minus the material trace of @p U under impulse @p lambda.
      Vector residual(const Field& U, const Vector& lambda) const;

      /// @returns Inverse combined mobility applied to @p mismatch using the solid inverse nodal masses @p inverse.
      Vector correct(const Vector& mismatch, const std::array<Vector, 3>& inverse) const;

      /// @returns Ball nodal impulses from @p lambda on a body with @p n nodes.
      Field force(const Vector& lambda, Index n) const;

      /// Apply @p lambda to the water and verify work against stage @p U.
      void apply(const Vector& lambda, const Field& U);

      Field mobility;
      Real step, diffusion, capillary, pressure, transient, work, mismatch, weight;
      Vec support;

    private:
      Basin& m_pool;
      Field m_predictor;
      std::array<Sparse, 3> m_div;
      Sparse m_stabilization;
      Eigen::SimplicialLDLT<Sparse> m_solver;
      Vector m_pressure, m_hydro, m_free;
      Sparse m_trace;
  };
}

#endif
