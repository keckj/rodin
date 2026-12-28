/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_COVER_H
#define RODIN_FREESURFACE_COVER_H

#include "Entry.h"

namespace FreeSurface
{
  /**
   * @brief Independent limiting cases for a loose covering on a P1 skin.
   *
   * ## Architecture
   *
   * A reference area carries a prescribed dry mass or a finite water capacity.
   * Only accepted compressive traces wet the material. Capturing water at rest
   * changes inertia and velocity at fixed momentum after the coupled step.
   * The alternative elastic model adds a discrete potential gradient during
   * every material iteration. The shape option acts on the reference mesh.
   */
  class Cover
  {
    public:
      /// @param name Single option following the off opening rule.
      /// @param value Physical input in the units of the command line.
      Cover(StringView name, Real value)
      {
        if (!std::isfinite(value) || (value < 0 && name != "bulge"))
          Alert::Exception() << "Invalid cover parameter." << Alert::Raise;
        constexpr Real milli = 0.001;
        if (name == "cloth")
          m_dry = milli * value / (density * radius);
        else if (name == "pickup")
          m_capacity = value / (density * radius);
        else if (name == "bulge")
          m_slope = milli * value / radius;
        else if (name == "knit")
          m_modulus = value / (shear * radius);
        else if (name == "bridge")
          m_bridge.reach = milli * value / radius;
        else
          Alert::Exception() << "Unknown cover option." << Alert::Raise;
      }

      /// @returns True for a nonzero cover input.
      explicit operator bool() const
      {
        return m_dry || m_capacity || m_slope || m_modulus || m_bridge.reach;
      }

      /// @returns Normalized height of the sheared envelope at reference point @p x.
      Real height(const Vec& x) const { return x.z() + m_slope * x.x(); }

      /// @returns The normalized vertical shear.
      Real slope() const { return m_slope; }

      /// @returns Whether accepted face reactions are needed.
      bool tracksWater() const { return m_capacity || m_bridge.reach; }

      /// @returns Opening restrictions, or null when the bridge is disabled.
      const Bridge* bridge() const { return m_bridge.reach ? &m_bridge : nullptr; }

      /// @returns Reference masses before adding the covering.
      const Vector& core() const { return m_core; }

      /// @returns Total residual mass of supported water at rest, in solver units.
      Real remaining() const { return m_remaining; }

      /**
       * Initialize on reference coordinates @p X and exterior faces @p faces.
       * Add dry mass to @p mass and update the free entries of @p inverse.
       */
      void prepare(const Field& X, const std::vector<Tri>& faces, Vector& mass,
        std::array<Vector, 3>& inverse)
      {
        m_core = mass;
        for (const auto& t : faces)
        {
          const Vec a = X.col(t[1]) - X.col(t[0]), b = X.col(t[2]) - X.col(t[0]);
          const Real area = a.cross(b).norm() / 2;
          if (!(area > 0))
            Alert::Exception() << "Degenerate cover face." << Alert::Raise;
          if (m_capacity)
          {
            m_available.emplace(t, area * m_capacity);
            m_remaining += area * m_capacity;
          }
          for (Index j = 0; j < 3; ++j)
          {
            const Index i = t[j], k = t[(j + 1) % 3];
            if (m_dry)
              mass[i] += area * m_dry / 3;
            if (m_modulus)
            {
              const Real length = (X.col(k) - X.col(i)).norm();
              m_edges.push_back({i, k, length, area * m_modulus / 3});
            }
          }
        }
        if (m_dry)
          update(mass, inverse);
      }

      /**
       * Consume accepted @p trace with signed @p impulse. At first compression
       * capture the face capacity into @p mass, adjusting @p inverse and @p V.
       * @returns Kinetic energy dissipated in inelastic capture.
       */
      Real accept(const std::vector<Trace>& trace, const Vector& impulse,
        Vector& mass, std::array<Vector, 3>& inverse, Field& V)
      {
        if (trace.size() != Index(impulse.size()))
          Alert::Exception() << "Missing cover reactions." << Alert::Raise;
        Real loss = 0;
        for (Index j = 0; j < trace.size(); ++j)
        {
          if (impulse[j] <= 0)
            continue;
          const Tri& t = trace[j].face;
          if (m_bridge.reach)
            m_bridge.wet.insert(t);
          const auto it = m_available.find(t);
          if (it == m_available.end())
            continue;
          const Real dm = it->second / 3;
          for (Index i : t)
          {
            const Real ratio = mass[i] / (mass[i] + dm);
            loss += dm * ratio * V.col(i).squaredNorm() / 2;
            V.col(i) *= ratio;
            mass[i] += dm;
          }
          m_remaining -= it->second;
          m_available.erase(it);
        }
        if (m_capacity)
          update(mass, inverse);
        return loss;
      }

      /**
       * Add the discrete potential gradient between @p X and @p Y to @p r.
       * Each family carries a third of the reference area. Summing the
       * squared excess stretches gives energy A K (lambda - slack)^2 under
       * equal biaxial stretch above slack. The secant in squared length acts
       * along the midpoint edge, preserving both force and moment balance.
       * @returns Endpoint elastic energy.
       */
      Real stretch(const Field& X, const Field& Y, Field& r) const
      {
        Real energy = 0;
        for (const auto& edge : m_edges)
        {
          const Vec a = (X.col(edge.j) - X.col(edge.i)) / edge.length;
          const Vec b = (Y.col(edge.j) - Y.col(edge.i)) / edge.length;
          const Real u = a.norm(), v = b.norm();
          if (u <= slack && v <= slack)
            continue;
          const Real p = std::max(Real(0), u - slack);
          const Real q = std::max(Real(0), v - slack);
          const Real secant = u > slack && v > slack ? p + q
            : v > slack ? q * q / (v - u) : p * p / (u - v);
          const Vec g = edge.weight * secant / (edge.length * (u + v)) * (a + b);
          r.col(edge.j) += g;
          r.col(edge.i) -= g;
          energy += edge.weight * q * q;
        }
        return energy;
      }

    private:
      /// Refresh free mobilities for @p mass in @p inverse without releasing symmetry.
      static void update(const Vector& mass, std::array<Vector, 3>& inverse)
      {
        for (auto& d : inverse)
        {
          for (Index i = 0; i < Index(mass.size()); ++i)
          {
            if (d[i] != 0)
              d[i] = 1 / mass[i];
          }
        }
      }

      struct Edge
      {
        Index i, j;
        Real length, weight;
      };

      static constexpr Real slack = 1.05; // Assumed 5% take-up for the loose knit.
      Real m_capacity = 0, m_dry = 0, m_modulus = 0, m_slope = 0, m_remaining = 0;
      Vector m_core;
      std::vector<Edge> m_edges;
      UnorderedMap<Tri, Real> m_available;
      Bridge m_bridge;
  };
}

#endif
