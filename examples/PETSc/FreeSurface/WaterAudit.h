/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @file WaterAudit.h
 * @brief Discrete water budgets and scheduled transfer tests.
 */
#ifndef RODIN_FREESURFACE_WATERAUDIT_H
#define RODIN_FREESURFACE_WATERAUDIT_H

#include "Entry.h"

namespace FreeSurface
{
  /// Optional replay diagnostics. All tabulated quantities include the mirror half.
  class WaterAudit
  {
    public:
      /// Use natural repairs for zero, otherwise schedule |count| transfers over steps.
      WaterAudit(Integer count, Index steps);

      /// Account for work and impulse from the predictor to the accepted projection.
      void project(const Basin& water, Real dt, const Field& predictor,
        const Field& pressure, const Field& impulse, const Field& accepted);

      /// Measure virtual material, sliding and rounded surfaces.
      void transport(
        const Basin& water, const Points& start, Real dt, const Field& crest);

      /// Record the swept surface from the previous trial to points.
      void shape(const Basin& water, const char* stage, const Points& points);

      /// Record stored mass, momentum, energy and mesh size.
      void record(const Basin& water, const char* stage);

      /// Classify donor loss by the receiving node.
      void mix(const Basin& water, const Vector& loss);

      /// Replace the quality trigger by the scheduled patch if requested.
      void select(const Basin& water, IndexVector& patch) const;

      /// @returns Whether to project back to the original mesh at once.
      bool reverse() const
      {
        return m_count < 0;
      }

    private:
      void write(const Basin& water, const char* stage, const Points& points,
        const Vector& mass, const Field& velocity);
      Integer m_count;
      Index m_steps, m_step = 0;
      Points m_previous;
      std::ofstream m_budget, m_rim, m_linear;
  };
}

#endif
