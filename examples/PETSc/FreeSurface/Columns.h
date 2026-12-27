/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_COLUMNS_H
#define RODIN_FREESURFACE_COLUMNS_H
#include "Entry.h"

namespace FreeSurface
{
  /**
   * @brief Streamwise continuity with piecewise linear test functions.
   *
   * ## Architecture
   *
   * Advect the old volume measure, including the cut nodes, with the
   * velocity used for momentum. Integrate the same tests on the new cut.
   * The constant and x are in the test space. Test height separately.
   */
  class Columns
  {
    using Four = std::array<Real, 4>;
    using Patch = std::array<Vec, 4>;
    Real m_low, m_pitch, m_height;
    Index m_count;
    Vector m_target;

    /// @returns Mean positive part of the affine coordinate with nodal values @p f.
    static Real positive(Four f)
    {
      std::sort(f.begin(), f.end());
      const auto [d, c, b, a] = f;
      if (a <= 0)
        return 0;
      if (b <= 0)
        return a * a * a * a / (4 * (a - b) * (a - c) * (a - d));
      if (c <= 0)
      {
        // Cancel the removable divided difference at a = b.
        const Real s = a + b, p = a * b, r = a * a + b * b;
        return (p * p * s - (c + d) * p * (r + p) + c * d * s * r) /
          (4 * (a - c) * (a - d) * (b - c) * (b - d));
      }
      const Real average = (a + b + c + d) / 4;
      if (d >= 0)
        return average;
      return average + d * d * d * d / (4 * (a - d) * (b - d) * (c - d));
    }

    /// @returns Streamwise coordinate of @p p in column units.
    Real coordinate(const Vec& p) const
    {
      return (p.x() - m_low) / m_pitch;
    }

    /// @returns Left knot at @p r, extrapolating on the end intervals.
    Index left(Real r) const
    {
      return Index(std::clamp(r, Real(0), Real(m_count - 2)));
    }

    /// Add @p volume times the mean of each hat on @p x to @p result by second differences of positive parts.
    void deposit(Vector& result, const Patch& x, Real volume) const
    {
      Four f;
      for (Index j = 0; j < 4; ++j)
        f[j] = coordinate(x[j]);
      const auto [lo, hi] = std::minmax_element(f.begin(), f.end());
      const Index i = left(*lo), end = left(*hi);
      const Real w = (f[0] + f[1] + f[2] + f[3]) / 4 - i;
      result[i] += volume * (1 - w);
      result[i + 1] += volume * w;
      for (Index k = i + 1; k <= end; ++k)
      {
        Four d;
        for (Index j = 0; j < 4; ++j)
          d[j] = f[j] - k;
        const Real a = volume * positive(d);
        result[k - 1] += a;
        result[k] -= 2 * a;
        result[k + 1] += a;
      }
    }

    /// Accumulate the integral @p value and its negative @p derivative on the negative part of @p d in cell @p t of @p pool.
    void clip(const Basin& pool, const Tet& t, const Vector& d,
      Vector& value, Field& derivative) const
    {
      Tet wet{}, dry{};
      Index n = 0, m = 0;
      for (Index i : t)
      {
        if (d[i] < 0)
          wet[n++] = i;
        else
          dry[m++] = i;
      }
      if (!n)
        return;
      const auto& x = pool.x;
      const auto add = [&](const Vec& a, const Vec& b, const Vec& c, const Vec& e,
                         Real sign = 1) {
        const Real v = std::abs((b - a).dot((c - a).cross(e - a))) / 6;
        deposit(value, {a, b, c, e}, sign * v);
        value[m_count] += sign * v * (a.z() + b.z() + c.z() + e.z()) / 4;
      };
      if (n >= 3)
        add(x[t[0]], x[t[1]], x[t[2]], x[t[3]]);
      if (n == 4)
        return;
      const auto point = [&](Index a, Index b) -> Vec {
        return x[a] + (d[a] / (d[a] - d[b])) * (x[b] - x[a]);
      };
      // Linearize the interface integral on each piece. Only the exact
      // volume residual controls acceptance of a step.
      const auto facet = [&](const Vec& a, const Vec& b, const Vec& c) {
        const Tensor inv = edges(x, t).inverse();
        const Vec u = inv * ((a + b + c) / 3 - x[t[0]]);
        const Four w{1 - u.sum(), u[0], u[1], u[2]};
        Vec g;
        for (Index k = 0; k < 3; ++k)
          g[k] = d[t[k + 1]] - d[t[0]];
        const Real area =
          (b - a).cross(c - a).norm() / (2 * (inv.transpose() * g).norm());
        const Real r = coordinate((a + b + c) / 3);
        const Index i = left(r);
        const Real height = (a.z() + b.z() + c.z()) / 3;
        for (Index k = 0; k < 4; ++k)
        {
          if (d[t[k]] == 0)
            continue;
          const Real s = coordinate(x[t[k]]);
          const Index j = left(s);
          for (Index l = 0; l < 2; ++l)
          {
            const Real z = area * w[k] * (l ? r - i : 1 - (r - i));
            derivative(i + l, j) += z * (1 - (s - j));
            derivative(i + l, j + 1) += z * (s - j);
            derivative(i + l, m_count) += z * (x[t[k]].z() - d[t[k]]);
          }
          const Real h = height * area * w[k];
          derivative(m_count, j) += h * (1 - (s - j));
          derivative(m_count, j + 1) += h * (s - j);
          derivative(m_count, m_count) += h * (x[t[k]].z() - d[t[k]]);
        }
      };
      const auto a = wet[0], b = wet[1], c = dry[0], e = dry[1];
      if (n == 1 || n == 3)
      {
        const auto i = n == 1 ? a : c;
        const auto& other = n == 1 ? dry : wet;
        const Vec p = point(i, other[0]), q = point(i, other[1]), r = point(i, other[2]);
        add(x[i], p, q, r, n == 1 ? 1 : -1);
        facet(p, q, r);
      }
      else
      {
        const Vec p = point(a, c), q = point(a, e), r = point(b, c), s = point(b, e);
        add(x[a], x[b], p, q);
        add(x[b], p, q, s);
        add(x[b], p, r, s);
        facet(p, q, s);
        facet(p, r, s);
      }
    }

    public:
      /// Transport the mass of @p old for @p dt to its material image.
      Columns(const Basin& old, Real dt)
        : m_low(old.low.x()), m_height(0), image(old.x)
      {
        const Real width = old.high.x() - m_low;
        // Match the coarse wall pitch. Keep full support on both end intervals.
        m_count = Index(std::ceil(width / 2)) + 1;
        m_pitch = width / (m_count - 1);
        for (Index i = 0; i < image.size(); ++i)
        {
          image[i] += dt * old.velocity.col(i);
          m_height += old.mass[i] * image[i].z();
        }
        source = portions(old, image);
        m_target = source.colwise().sum().transpose();
        m_height = m_height * old.volume / m_target.sum() + old.unresolved;
        m_target *= old.volume / m_target.sum();
      }

      Points image;
      Field source;

      /// @returns Lumped mass per vertex and test function on @p pool after moving to @p y.
      Field portions(const Basin& pool, const Points& y) const
      {
        Field result = Field::Zero(pool.x.size(), m_count);
        Vector weights = Vector::Zero(m_count);
        for (const auto& t : pool.wet)
        {
          weights.setZero();
          deposit(weights, {y[t[0]], y[t[1]], y[t[2]], y[t[3]]},
            rho * edges(pool.x, t).determinant() / 24);
          for (Index j = 0; j < m_count; ++j)
          {
            if (weights[j] > 0)
            {
              for (Index i : t)
                result(i, j) += weights[j];
            }
          }
        }
        return result;
      }

      /// Fit the negative region of @p d in @p pool to transported mass, with the original @p snap, @p tolerance and iteration @p limit.
      void fit(Basin& pool, Vector& d, Real snap, Real tolerance, Index limit) const
      {
        const Vector initial = d, start = pool.phi;
        // A flat free surface has no independent height variation at
        // fixed volume. Carry any unresolved vertical moment forward.
        for (bool height : {true, false})
        {
          d = initial;
          pool.phi = start;
          for (Index iteration = 0; iteration < limit; ++iteration)
          {
            for (Real& v : d)
            {
              if (std::abs(v) < snap)
                v = 0;
            }
            Vector value = Vector::Zero(m_count + 1);
            Field derivative = Field::Zero(m_count + 1, m_count + 1);
            for (const auto& t : pool.background)
              clip(pool, t, d, value, derivative);
            Vector residual = value;
            residual.head(m_count) -= m_target;
            residual[m_count] -= m_height;
            if (!residual.allFinite() || !derivative.allFinite())
              Alert::Exception() << "Invalid mass transport." << Alert::Raise;
            if (residual.head(m_count).cwiseAbs().sum() < tolerance / 2 &&
              (!height || std::abs(residual[m_count]) < tolerance))
            {
              pool.unresolved = -residual[m_count];
              return;
            }
            if (!height)
            {
              residual[m_count] = 0;
              derivative.row(m_count).setZero();
              derivative.col(m_count).setZero();
              derivative(m_count, m_count) = 1;
            }
            const Vector a = derivative.colPivHouseholderQr().solve(residual);
            // Reject a height solve that would reverse the vertical
            // level gradient or shift a column by more than one pitch.
            if (height &&
              (std::abs(a[m_count]) > 1 || a.head(m_count).cwiseAbs().maxCoeff() > pool.h))
              break;
            for (Index i = 0; i < d.size(); ++i)
            {
              if (!d[i])
                continue;
              const Real r = coordinate(pool.x[i]);
              const Index j = left(r);
              const Real change = a[j] + (r - j) * (a[j + 1] - a[j]) +
                a[m_count] * (pool.x[i].z() - d[i]);
              d[i] += change;
              pool.phi[i] += change;
            }
          }
        }
        Alert::Exception() << "Mass transport did not converge." << Alert::Raise;
      }
  };
}
#endif
