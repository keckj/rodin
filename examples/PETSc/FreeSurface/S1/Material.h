/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_S1_MATERIAL_H
#define RODIN_FREESURFACE_S1_MATERIAL_H

#include "../Entry.h"
#include <memory>

namespace FreeSurface
{
  /**
   * @brief Deformation in translating coordinates with the mean impulse removed.
   *
   * ## Architecture
   *
   * All public fields use the water units. A trial integrates from x,v to
   * y,u. Only acceptance advances the stored state and work integrals.
   */
  class Material
  {
    struct Solver;
    std::unique_ptr<Solver> m_solver;
    Real m_speed, m_scale;
    bool m_stiff;
    Real m_constraint, m_loss, m_stored, m_kinetic, m_work, m_jmin, m_momentum;
    Index m_bisections;

    static constexpr Real modulus = 1.e14; ///< Pa in the stiff verification.

    /// @param step Water time interval, in R/U.
    void linearize(Real step);

    public:
      Field reference, x, v, y, u;
      Vector mass;
      std::vector<Tri> faces;

      /// @param speed Velocity scale in m/s. @param stiff Use the stiff linearization.
      Material(Real speed, bool stiff);

      ~Material();

      /// Compare the identity tangent and volume derivative with centred differences.
      void verify();

      /// @param impulse Nodal impulse. @param dt Water interval.
      void trial(const Field& impulse, Real dt);

      /// @param impulse Accepted nodal impulse. @param dt Water interval.
      void accept(const Field& impulse, Real dt);

      /// @returns True for the nonlinear material.
      bool nonlinear() const
      {
        return !m_stiff;
      }

      /// Form the tangent volume constraints for a velocity impulse at x.
      void project();

      /**
       * @param constraintWork Optional accumulator for the multiplier work.
       * @returns Constrained velocity jump for relative @p impulse.
       */
      Field response(const Field& impulse, Real* constraintWork = nullptr) const;

      /// @param impulse Relative material load at the film projection.
      void kick(const Field& impulse);

      /// @param header Write column names. @param out CSV history.
      void record(bool header, std::ostream& out) const;
  };
}

#endif
