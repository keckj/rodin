/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_IMPACT_H
#define RODIN_FREESURFACE_IMPACT_H

#include <Eigen/SparseCholesky>
#include <Eigen/IterativeLinearSolvers>
#include <functional>
#include "Entry.h"

namespace FreeSurface
{
  class WetPatch;

  /**
   * @brief Water response to nodal normal impulses.
   *
   * ## Architecture
   *
   * Project the predictor by a stabilized pressure impulse. Constrain
   * the normal gap on moving faces by supporting planes. Use a restricted
   * pressure response only for the elastic iteration's derivative. Check
   * the resulting gap with the global pressure and full material step.
   */
  class Impact
  {
    public:
      /// Assemble the water response on @p pool for step @p dt.
      Impact(Basin& pool, Real dt);

      /**
       * Project at @p centre with ball velocity @p V and inverse translational
       * mass @p inverse. Skip contact for @p cavity. Apply @p suction only at
       * initial touching witnesses.
       * @returns Impulse on the ball.
       */
      Vec solve(
        Vec centre, Field& V, Real inverse, bool cavity, Suction suction = Suction::Off);

      /**
       * Material step under a trial impulse. It returns the endpoint
       * coordinates and records the time mean of each moment arm.
       */
      std::function<Field(const Field&)> material;
      Field start, arms;
      std::array<Vector, 3> diagonal;
      Real step, work, mismatch, moment;
      Vec support;

      /// Accepted normal impulses in the order of the contact witnesses.
      Vector* reactions = nullptr;

    private:
      Basin& m_pool;
      Field m_predictor;
      std::array<Sparse, 3> m_div;
      Eigen::SimplicialLDLT<Sparse> m_solver;
      Vector m_pressure;
      Sparse m_system;
      Eigen::ConjugateGradient<Sparse, Eigen::Lower | Eigen::Upper> m_cg;
      bool m_iterative = false;
      Vector pressure(const Vector& rhs) const;
      void rigidContact(const Vec& velocity, Real inverse, Vector& p, Vector& lambda,
        const WetPatch* patch);
      Optional<Vec> project(
        Vec centre, Field& V, Real inverse, bool cavity, WetPatch* patch);
  };
}

#endif
