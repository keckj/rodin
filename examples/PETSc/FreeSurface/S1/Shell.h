/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_S1_SHELL_H
#define RODIN_FREESURFACE_S1_SHELL_H

#include "../L1/Water.h"

namespace Entry
{
  /**
   * @brief A radial ALE extension for the L1 dual mesh.
   *
   * ## Architecture
   *
   * A fixed ray passes through each angular dual corner. A radial layer
   * interpolates the distance between its wall point and the fixed outer
   * shell. Positive ordered radii keep the triangular cones disjoint.
   * Each face shared by two layers has one oriented swept volume.
   */
  class Shell
  {
    Index m_x, m_y, m_plane, m_stride;
    std::vector<Real> m_layers, m_initial, m_offsets, m_cones, m_next;
    std::vector<Vec> m_positions;
    std::vector<Real> m_baseK, m_floor;
    bool m_regrid;
    Index m_repairs;

    /// @returns The four corner indices on the lower radial face of dual @p i.
    std::array<Index, 4> corners(Index i) const
    {
      const Index a =
        (i / m_plane) * m_stride + i % m_x + (i % m_plane / m_x) * (m_x + 1);
      return {a, a + m_x + 1, a + m_x + 2, a + 1};
    }

    /// @param radii Wall distances on corner rays. @param cones Output signed volumes.
    void map(const std::vector<Real>& radii, std::vector<Real>& cones)
    {
      const Real outer = m_layers.back();
      for (Index j = 0; j < m_stride; ++j)
      {
        if (!(radii[j] > 0 && radii[j] < outer))
          Alert::Exception() << "Wall radius outside shell at " << j << Alert::Raise;
      }
      for (Index k = 0; k < m_layers.size(); ++k)
      {
        const Real r = m_layers[k], weight = (outer - r) / (outer - 1);
        for (Index j = 0; j < m_stride; ++j)
        {
          const Index i = k * m_stride + j;
          const Real mapped = r + weight * (radii[j] - 1);
          m_positions[i] = std::max(mapped, m_floor[i]) * rays[j];
        }
        for (Index i = k * m_plane; i < (k + 1) * m_plane; ++i)
        {
          const auto [a, b, c, d] = corners(i);
          const auto& p = m_positions;
          // Split along the same diagonal before and after the move.
          cones[i] = p[a].dot((p[b] - p[d]).cross(p[c])) / 6;
          if (!(cones[i] > 0))
            Alert::Exception() << "Nonpositive cone " << i << Alert::Raise;
        }
      }
    }

    public:
      std::vector<Vec> rays, directions;
      std::vector<Real> wallRate;

      /// @param axes Tensor factors from the pressure calculation.
      explicit Shell(const std::array<Line, 3>& axes)
        : m_x(axes[0].x.size()),
          m_y(axes[1].x.size()),
          m_plane(m_x * m_y),
          m_stride((m_x + 1) * (m_y + 1)),
          m_regrid(std::getenv("S1_REGRID") != nullptr),
          m_repairs(0)
      {
        std::array<std::vector<Real>, 3> cuts;
        for (Index d = 0; d < 3; ++d)
        {
          const auto& x = axes[d].x;
          cuts[d].push_back(x.front());
          for (Index j = 1; j < x.size(); ++j)
            cuts[d].push_back((x[j - 1] + x[j]) / 2);
          cuts[d].push_back(x.back());
        }
        m_layers = cuts[2];
        for (Real y : cuts[1])
        {
          for (Real x : cuts[0])
            rays.push_back(position({x, y, 1}));
        }
        for (Real y : axes[1].x)
        {
          for (Real x : axes[0].x)
            directions.push_back(position({x, y, 1}));
        }
        wallRate.resize(m_plane);
        m_positions.resize(m_stride * m_layers.size());
        m_floor.resize(m_positions.size());
        m_cones.resize(m_plane * m_layers.size());
        m_next.resize(m_cones.size());
        map(std::vector<Real>(m_stride, 1), m_cones);
        for (Index k = 0; k < axes[2].x.size(); ++k)
        {
          for (Index j = 0; j < m_plane; ++j)
          {
            const Index i = m_initial.size();
            const Vec q(axes[0].x[j % m_x], axes[1].x[j / m_x], axes[2].x[k]);
            const Real f = q.z() / (1 + q.head<2>().squaredNorm() / 4);
            const Real volume =
              axes[0].mass[j % m_x] * axes[1].mass[j / m_x] * axes[2].mass[k] * f * f;
            m_initial.push_back(volume);
            m_offsets.push_back(volume - (m_cones[i + m_plane] - m_cones[i]));
          }
        }
      }

      /// @returns Number of local radial repairs including trial activations.
      Index repairs() const
      {
        return m_repairs;
      }

      /// @returns Reference capacities for the geometric conservation check.
      const auto& initial() const
      {
        return m_initial;
      }

      /// @returns Coordinates at all radial levels.
      const auto& positions() const
      {
        return m_positions;
      }

      /// @returns Four oriented corners of radial face @p i.
      auto face(Index i) const
      {
        return corners(i);
      }

      /// @returns Number of angular supports.
      Index plane() const
      {
        return m_plane;
      }

      /**
       * @param radii Trial wall radii.
       * @param dt Trial duration.
       * @param capacity End volumes.
       * @param swept Grid rate at the outer radial face of every support.
       */
      void trial(const std::vector<Real>& radii, Real dt, std::vector<Real>& capacity,
        std::vector<Real>& swept)
      {
        map(radii, m_next);
        if (m_regrid)
        {
          // A shared corner correction can reduce the next outward layer.
          // Process the layers in order and recompute every affected cone.
          for (Index k = 1; k < m_layers.size(); ++k)
          {
            bool raised = false;
            for (Index j = k * m_plane; j < (k + 1) * m_plane; ++j)
            {
              const Index i = j - m_plane;
              const Real volume = m_next[j] - m_next[i];
              if (volume + m_offsets[i] > 0)
                continue;
              if (!(volume > 0 && k + 1 < m_layers.size()))
                Alert::Exception() << "Unrepairable shell layer." << Alert::Raise;
              const Real factor =
                std::cbrt((m_next[i] - m_offsets[i] + volume / 2) / m_next[j]);
              for (Index n : corners(j))
              {
                const Real target = factor * m_positions[n].norm();
                if (target > m_layers[k])
                  Alert::Exception() << "Cut exceeds reference radius." << Alert::Raise;
                m_floor[n] = std::max(m_floor[n], target);
              }
              ++m_repairs;
              raised = true;
            }
            if (raised)
              map(radii, m_next);
          }
          if (m_repairs)
          {
            for (Index j = m_stride; j < m_positions.size(); ++j)
            {
              if (!(m_positions[j].squaredNorm() >
                    m_positions[j - m_stride].squaredNorm()))
                Alert::Exception() << "Crossed shell cuts." << Alert::Raise;
            }
          }
        }
        for (Index i = 0; i < m_plane; ++i)
          wallRate[i] = (m_next[i] - m_cones[i]) / dt;
        for (Index i = 0; i < m_initial.size(); ++i)
        {
          const Index j = i + m_plane;
          swept[i] = (m_next[j] - m_cones[j]) / dt;
          capacity[i] = m_offsets[i] + (m_next[j] - m_next[i]);
          if (!(capacity[i] > 0 && m_next[j] > m_next[i]))
            Alert::Exception() << "Invalid dual capacity at " << i << Alert::Raise;
        }
      }

      /// Accept the last trial without remapping water.
      void commit()
      {
        m_cones.swap(m_next);
      }

      /**
       * @param nodes Water supports. @param rows Pressure coefficients.
       * @param edges Internal faces. @param ports Outer faces.
       */
      void metrics(std::vector<Node>& nodes, std::vector<Row>& rows,
        std::vector<Edge>& edges, std::vector<Port>& ports)
      {
        if (m_baseK.empty())
        {
          for (const auto& e : edges)
            m_baseK.push_back(e.stiffness);
        }
        const auto& p = m_positions;
        const auto area = [](const Face& f) -> Vec {
          const auto& x = f.corners;
          return (x[2] - x[0]).cross(x[3] - x[1]) / 2;
        };
        for (Index i = 0; i < nodes.size(); ++i)
        {
          const auto [a, b, c, d] = corners(i);
          if (i < m_plane)
            nodes[i].wall = area(Face{{p[a], p[b], p[c], p[d]}});
          Real low = p[a].z(), high = low;
          for (Index j : {a, b, c, d})
          {
            low = std::min({low, p[j].z(), p[j + m_stride].z()});
            high = std::max({high, p[j].z(), p[j + m_stride].z()});
          }
          nodes[i].depth = -1 - (high + low) / 2;
          nodes[i].width = high - low;
          rows[i].diag = 0;
        }
        const Index s = m_stride;
        Index index = 0;
        for (auto& e : edges)
        {
          const auto [a, b, c, d] = corners(e.i);
          const Index k = e.i / m_plane;
          const Real r = m_layers[k + 1];
          const Real top =
            (p[a + s].norm() + p[b + s].norm() + p[c + s].norm() + p[d + s].norm()) / 4;
          const Real stretch = (m_floor[a] > 0 || m_floor[a + s] > 0)
            ? (p[a + s].norm() - p[a].norm()) / (m_layers[k + 1] - m_layers[k])
            : (m_layers.back() - p[a % m_stride].norm()) / (m_layers.back() - 1);
          // Keep the diagonal metric terms and omit cross derivatives.
          if (e.axis == 0)
            e.face = {{p[d], p[d + s], p[c + s], p[c]}};
          else if (e.axis == 1)
            e.face = {{p[b], p[c], p[c + s], p[b + s]}};
          else
            e.face = {{p[a + s], p[b + s], p[c + s], p[d + s]}};
          e.area = area(e.face);
          e.stiffness =
            m_baseK[index++] * (e.axis == 2 ? (top / r) * (top / r) / stretch : stretch);
          rows[e.i].diag += e.stiffness;
          rows[e.j].diag += e.stiffness;
          rows[e.i].k[2 * e.axis + 1] = rows[e.j].k[2 * e.axis] = e.stiffness;
        }
        // L1 registers low x, high x, high y, then high r at each node.
        Index next = 0;
        for (Index i = 0; i < nodes.size(); ++i)
        {
          const auto [a, b, c, d] = corners(i);
          const auto port = [&](Face f) {
            auto& out = ports.at(next++);
            if (out.i != i)
              Alert::Exception() << "Port incidence mismatch." << Alert::Raise;
            out.face = f;
            out.area = area(f);
            rows[i].diag += out.area.squaredNorm() / nodes[i].volume;
          };
          if (i % m_x == 0)
            port({{p[a], p[b], p[b + s], p[a + s]}});
          if (i % m_x + 1 == m_x)
            port({{p[d], p[d + s], p[c + s], p[c]}});
          if ((i % m_plane) / m_x + 1 == m_y)
            port({{p[b], p[c], p[c + s], p[b + s]}});
          if (i + m_plane >= nodes.size())
            port({{p[a + s], p[b + s], p[c + s], p[d + s]}});
        }
      }
  };
}
#endif
