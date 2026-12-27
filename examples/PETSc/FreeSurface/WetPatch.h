/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_WETPATCH_H
#define RODIN_FREESURFACE_WETPATCH_H

#include "Entry.h"

namespace FreeSurface
{
  /**
   * @brief Air access to touching triangles over one material interval.
   *
   * ## Architecture
   *
   * Collapse duplicate opening constraints, preserving the area of each
   * supporting water triangle. The opening rows precede the swept cuts.
   * Flood the surface dual graph from open edges after a converged solve.
   * Every repeat removes at least one opening row for the rest of the step.
   * No distance per iteration or relaxation time enters the release rule.
   */
  class WetPatch
  {
    public:
      /// Locate contacts on @p pool against @p start for @p dt under @p rule.
      WetPatch(Basin& pool, const Field& start, Real dt, Suction rule);

      /// Append the surviving constraints to the empty cut list.
      void seed() const;

      /// @returns The count of opening constraints in the current trial.
      Index size() const { return m_active.size(); }

      /// @returns Whether to advance with the unmodified compressive solve.
      bool unilateral() const { return m_unilateral; }

      /// @returns The lower impulse bound of opening row @p i.
      Real lower(Index i) const { return m_rows[m_active[i]].lower; }

      /// @returns Whether to discard this trial with impulses @p lambda and solve again.
      bool release(const Vector& lambda);

    private:
      struct Row
      {
        Trace trace;
        Real area, lower;
      };

      Basin& m_pool;
      Suction m_rule;
      std::vector<Row> m_rows;
      UnorderedMap<Tri, Index> m_owner;
      IndexVector m_active;
      IndexSet m_released;
      Real m_step;
      Index m_round;
      bool m_unilateral;
  };
}

#endif
