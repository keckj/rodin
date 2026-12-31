/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#ifndef RODIN_ENTRY_PROJECTION_H
#define RODIN_ENTRY_PROJECTION_H

#include <Rodin/Alert.h>
#include "Grid.h"

namespace Entry
{
  /**
   * @brief Unilateral pressure on the meridian P1 stiffness.
   *
   * ## Architecture
   *
   * Active rows use the two lower neighbours of the logical triangulation.
   * Incomplete LDL with partial row-sum compensation preconditions the
   * iteration. A scalar recoil couples the rows through the wall trace.
   * The stopping test uses the true complementarity residual in volume.
   */
  class Projection
  {
    struct Row
    {
      Real diag = 0, left = 0, down = 0;
      Real rhs = 0, recoil = 0;
    };

    const Grid& m_grid;
    int m_size, m_width;
    std::vector<Row> m_rows;
    std::vector<int> m_active;
    std::vector<Real> m_inv, m_c, m_r, m_z, m_d, m_q;

    // Inactive entries of all solve vectors are zero. Padding permits two
    // branch-free lower triangular reads in the forward substitution.
    void prepare()
    {
      for (int i : m_active)
      {
        const auto& a = m_rows[i];
        m_inv[i + m_width] = a.diag;
      }
      // MIC(0), conventional near-complete row compensation and pivot guard.
      constexpr Real compensation = 0.97, minimum = 0.25;
      for (int i : m_active)
      {
        const auto& a = m_rows[i];
        const int k = i + m_width;
        const Real pivot = m_inv[k] < minimum * a.diag ? a.diag : m_inv[k];
        m_inv[k] = 1 / pivot;
        const Real x = m_rows[i + 1].left, y = m_rows[k].down;
        const Real cross = compensation * x * y / pivot;
        m_inv[k + 1] -= x * x / pivot + cross;
        m_inv[k + m_width] -= y * y / pivot + cross;
      }
    }

    Real apply()
    {
      for (int i : m_active)
      {
        const auto& a = m_rows[i];
        const int k = i + m_width;
        m_z[k] = (m_r[i] + a.left * m_z[k - 1] + a.down * m_z[i]) * m_inv[k];
      }
      Real norm = 0;
      for (auto it = m_active.rbegin(); it != m_active.rend(); ++it)
      {
        const int i = *it, k = i + m_width;
        m_z[k] += m_inv[k] * (m_rows[i + 1].left * m_z[k + 1] +
                              m_rows[k].down * m_z[k + m_width]);
        norm += m_r[i] * m_z[k];
      }
      return norm;
    }

    Real multiply(const std::vector<Real>& x, Real inverseMass)
    {
      Real b = 0, product = 0;
      for (int i = 0; i < m_width; ++i)
        b += m_grid.nodes[i].wall * x[i + m_width];
      b *= inverseMass;
      for (int i : m_active)
      {
        const auto& a = m_rows[i];
        const int k = i + m_width;
        m_q[i] = a.diag * x[k] - a.left * x[k - 1] - a.down * x[i] -
                 m_rows[i + 1].left * x[k + 1] - m_rows[k].down * x[k + m_width] +
                 a.recoil * b;
        product += m_q[i] * x[k];
      }
      return product;
    }

    public:
      std::vector<Real> p;
      int iterations;
      Real error, impulse;

      explicit Projection(const Grid& grid)
        : m_grid(grid), m_size(grid.count - grid.stride), m_width(grid.stride),
          m_rows(grid.count), m_inv(grid.count + m_width), m_c(m_inv), m_r(m_size),
          m_z(m_inv), m_d(m_inv), m_q(m_size), p(grid.count)
      {}

      /// Solve in pressure impulse units. Far Dirichlet values are supplied in p.
      void solve(const std::vector<Real>& gap, Real dt, Real inverseMass,
                 const std::vector<unsigned char>& signedRow)
      {
        constexpr Real volumeTolerance = 2.e-11;
        // Allow a moving active front to cross the radial grid twice.
        const int maxPasses = std::max(60, 2 * m_grid.layers);
        constexpr int maxIterations = 1500;
        iterations = 0;
        std::fill(m_rows.begin(), m_rows.end(), Row{});
        for (int i = 0; i < m_size; ++i)
          m_rows[i].rhs = -gap[i] / dt;
        for (const auto& e : m_grid.faces)
        {
          if (e.a >= m_size)
            continue;
          auto& a = m_rows[e.a];
          auto& b = m_rows[e.b];
          a.diag += e.mobility;
          b.diag += e.mobility;
          a.rhs -= e.flux;
          b.rhs += e.flux;
          a.recoil += e.fraction * e.area[1];
          b.recoil -= e.fraction * e.area[1];
          if (e.b >= m_size)
            a.rhs += e.mobility * p[e.b];
          else if (e.b == e.a + 1)
            b.left = e.mobility;
          else
            b.down = e.mobility;
        }
        // Select rows from the current multiplier and residual. The nonsymmetric
        // wet fraction enters only the recoil update. Restart on true residual.
        for (int pass = 0; pass < maxPasses; ++pass)
        {
          impulse = 0;
          for (int i = 0; i < m_width; ++i)
            impulse += m_grid.nodes[i].wall * p[i];
          error = 0;
          m_active.clear();
          std::fill(m_c.begin(), m_c.end(), 0);
          for (int i = 0; i < m_size; ++i)
          {
            const auto& a = m_rows[i];
            Real off = m_rows[i + 1].left * p[i + 1] + m_rows[i + m_width].down * p[i + m_width];
            if (i > 0)
              off += a.left * p[i - 1];
            if (i >= m_width)
              off += a.down * p[i - m_width];
            const Real rhs = a.rhs + off - a.recoil * impulse * inverseMass;
            const Real projected = signedRow[i] ? rhs : std::max(0., rhs);
            error = std::max(error, std::abs(projected - a.diag * p[i]) * dt /
                                    m_grid.nodes[i].volume);
            if (signedRow[i] || rhs > 0 || (pass == 0 && gap[i] == 0))
            {
              m_active.push_back(i);
              m_c[i + m_width] = p[i];
            }
          }
          if (error <= volumeTolerance)
            return;
          std::fill(p.begin(), p.begin() + m_size, 0);
          if (m_active.empty())
            continue;
          std::fill(m_z.begin(), m_z.end(), 0);
          std::fill(m_d.begin(), m_d.end(), 0);
          prepare();
          multiply(m_c, inverseMass);
          for (int i : m_active)
            m_r[i] = m_rows[i].rhs - m_q[i];
          Real previous = 0;
          // Terminate on the maximum defect in fraction, including axis cells.
          for (int j = 0; j < maxIterations; ++j)
          {
            Real worst = 0;
            for (int i : m_active)
              worst = std::max(worst, std::abs(m_r[i]) / m_grid.nodes[i].volume);
            if (worst * dt < volumeTolerance / 2)
              break;
            ++iterations;
            const Real norm = apply();
            const Real beta = j ? norm / previous : 0;
            for (int i : m_active)
            {
              const int k = i + m_width;
              m_d[k] = m_z[k] + beta * m_d[k];
            }
            const Real alpha = norm / multiply(m_d, inverseMass);
            if (!std::isfinite(alpha))
              Alert::Exception() << "Nonfinite pressure iteration." << Alert::Raise;
            for (int i : m_active)
            {
              m_c[i + m_width] += alpha * m_d[i + m_width];
              m_r[i] -= alpha * m_q[i];
            }
            previous = norm;
          }
          for (int i : m_active)
            p[i] = signedRow[i] ? m_c[i + m_width] : std::max(0., m_c[i + m_width]);
        }
        Alert::Exception() << "Pressure active set failed at " << error << Alert::Raise;
      }
  };
}
#endif
