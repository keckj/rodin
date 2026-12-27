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
   * contact nodes. Enforce equal normal speed under compression and
   * allow separation at zero load. Back substitute after convergence.
   */
  class Impact
  {
    public:
      /// Assemble the response on @p pool for step @p dt. With @p ambient enforce zero gauge pressure on free faces.
      Impact(Basin& pool, Real dt, bool ambient);

      /// @returns Water normal velocity minus the material trace of @p U under impulse @p lambda.
      Vector residual(const Field& U, const Vector& lambda) const;

      /// @returns Combined mobility using the solid inverse nodal masses @p inverse.
      Field combined(const std::array<Vector, 3>& inverse) const;

      /// @returns Nonpositive impulse for mobility @p A and free relative speed @p b.
      static Vector compress(const Field& A, const Vector& b);

      /// @returns Violation of normal contact at relative speed @p r and impulse @p lambda.
      static Real violation(Real r, Real lambda)
      {
        return lambda < 0 ? std::abs(r) : std::max(-r, Real(0));
      }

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
