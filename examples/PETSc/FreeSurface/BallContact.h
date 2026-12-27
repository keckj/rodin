/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_BALLCONTACT_H
#define RODIN_FREESURFACE_BALLCONTACT_H

#include "Entry.h"

namespace FreeSurface
{
  /**
   * @brief Discrete gradient of a repulsive skin energy.
   *
   * ## Architecture
   *
   * Sweep padded boxes of disjoint vertex-face and edge-edge pairs.
   * Keep pairs reachable from the old positions within a displacement bound.
   * Rebuild on exceeding that bound. The closest points give a separating
   * direction and a secant in the squared distance, including switches
   * between closest features. The mirror contributes half a pair per vertex.
   */
  class BallContact
  {
    friend struct Basin;
    using Weights = Math::FixedSizeMatrix<Real, 4, 1>;
    using Patch = Math::FixedSizeMatrix<Real, 3, 4>;

    struct Feature
    {
      Tri nodes;
      Index count;
      Vec low, high;
    };

    struct Pair
    {
      Tet nodes;
      Index split;
      Patch x;
      Weights a;

      /// @returns Minimizing signed barycentric weights on the two simplices at @p z.
      Weights closest(const Patch& z) const
      {
        // The difference set is a triangle or a parallelogram. Project
        // onto its plane, then check the closed sides if necessary.
        const Vec e = z.col(split == 1 ? 2 : 1) - z.col(split == 1 ? 1 : 0);
        const Vec f =
          split == 1 ? Vec(z.col(3) - z.col(1)) : Vec(z.col(2) - z.col(3));
        const Vec n = e.cross(f);
        const Real d = n.squaredNorm();
        if (d > 0)
        {
          const Vec target =
            split == 1 ? Vec(z.col(0) - z.col(1)) : Vec(z.col(2) - z.col(0));
          const Real s = target.cross(f).dot(n) / d, t = e.cross(target).dot(n) / d;
          if (s >= 0 && t >= 0)
          {
            if (split == 1 && s + t <= 1)
              return Weights(1, s + t - 1, -s, -t);
            if (split == 2 && s <= 1 && t <= 1)
              return Weights(1 - s, s, t - 1, -t);
          }
        }
        Weights best = Weights::Zero();
        Real distance = std::numeric_limits<Real>::infinity();
        const auto side = [&](Index i, Index j, Index k) {
          const Vec edge = z.col(k) - z.col(j);
          const Real t = std::clamp(
            edge.dot(z.col(i) - z.col(j)) / edge.squaredNorm(), Real(0), Real(1));
          const Real r = (z.col(i) - z.col(j) - t * edge).squaredNorm();
          if (r < distance)
          {
            distance = r;
            best.setZero();
            best[i] = 1;
            best[j] = t - 1;
            best[k] = -t;
            if (i >= split)
              best *= -1;
          }
        };
        side(0, 2, 3);
        if (split == 1)
        {
          side(0, 1, 2);
          side(0, 3, 1);
        }
        else
        {
          side(1, 2, 3);
          side(2, 0, 1);
          side(3, 0, 1);
        }
        return best;
      }

      /// @returns Whether @p n strictly separates the simplices at @p z.
      bool separate(const Patch& z, const Vec& n) const
      {
        const Weights h = z.transpose() * n;
        return h.head(split).minCoeff() > h.tail(4 - split).maxCoeff();
      }
    };

    public:
      /// Initialize from reference points @p X and triangles @p faces, with optional @p half symmetry.
      BallContact(const Field& X, const std::vector<Tri>& faces, bool half)
        : m_bound(0),
          m_gap(std::numeric_limits<Real>::max())
      {
        std::vector<std::array<Index, 2>> edges;
        for (auto t : faces)
        {
          m_features.push_back({t, 3, {}, {}});
          std::sort(t.begin(), t.end());
          edges.push_back({t[0], t[1]});
          edges.push_back({t[1], t[2]});
          edges.push_back({t[0], t[2]});
        }
        std::sort(edges.begin(), edges.end());
        edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
        for (const auto& [i, j] : edges)
        {
          m_gap = std::min(m_gap, (X.col(i) - X.col(j)).norm());
          m_features.push_back({{i, j, j}, 2, {}, {}});
          m_nodes.push_back(i);
          m_nodes.push_back(j);
        }
        std::sort(m_nodes.begin(), m_nodes.end());
        m_nodes.erase(std::unique(m_nodes.begin(), m_nodes.end()), m_nodes.end());
        for (Index i : m_nodes)
        {
          m_features.push_back({{i, i, i}, 1, {}, {}});
          if (half && X(1, i) > 0)
            m_mirror.push_back(i);
        }
        // Numerical thickness, one tenth of the shortest reference edge.
        // Energy scale G times the corresponding patch area times thickness.
        constexpr Real fraction = 0.1;
        m_gap *= fraction;
        m_scale = m_gap * m_gap * m_gap / (fraction * fraction);
      }

      /**
       * @brief Accumulate the potential gradient in @p r and endpoint energy in @p energy.
       * @param X Old positions.
       * @param Y Trial endpoint.
       * @param first Start a new step, invalidating the old pair list.
       * @returns False if separation over the linear trajectory is uncertified.
       */
      bool apply(const Field& X, const Field& Y, bool first, Field& r, Real& energy)
      {
        energy = 0;
        Real step = 0;
        for (Index i : m_nodes)
          step = std::max(step, (Y.col(i) - X.col(i)).squaredNorm());
        if (first || step > m_bound * m_bound)
        {
          // A spare half gap avoids rebuilding on small changes of predictor.
          m_bound = std::sqrt(step) + m_gap / 2;
          const Real pad = m_gap + 2 * m_bound;
          m_pairs.clear();
          for (auto& f : m_features)
          {
            f.low = f.high = X.col(f.nodes[0]);
            for (Index i = 1; i < f.count; ++i)
            {
              f.low = f.low.cwiseMin(X.col(f.nodes[i]));
              f.high = f.high.cwiseMax(X.col(f.nodes[i]));
            }
          }
          std::sort(m_features.begin(), m_features.end(),
            [](const auto& a, const auto& b) { return a.low.x() < b.low.x(); });
          for (auto i = m_features.begin(); i != m_features.end(); ++i)
          {
            for (auto j = i + 1; j != m_features.end() && j->low.x() <= i->high.x() + pad;
                 ++j)
            {
              if (i->count + j->count != 4 ||
                (i->low.array() > j->high.array() + pad).any() ||
                (j->low.array() > i->high.array() + pad).any())
                continue;
              const auto& a = i->count <= j->count ? *i : *j;
              const auto& b = i->count <= j->count ? *j : *i;
              if (std::ranges::any_of(a.nodes, [&](Index k) {
                    return std::ranges::find(b.nodes, k) != b.nodes.end();
                  }))
                continue;
              Pair pair;
              pair.split = a.count;
              for (Index k = 0; k < 4; ++k)
              {
                pair.nodes[k] = k < a.count ? a.nodes[k] : b.nodes[k - a.count];
                pair.x.col(k) = X.col(pair.nodes[k]);
              }
              pair.a = pair.closest(pair.x);
              if ((pair.x * pair.a).squaredNorm() <= pad * pad)
                m_pairs.push_back(pair);
            }
          }
        }
        // psi(s) = scale * (1-s)_+^2 / s, s = squared distance / gap^2.
        const Real g = m_gap * m_gap;
        const auto secant = [&](Real a, Real b, Real factor) {
          const Real x = std::min(a / g, Real(1)), y = std::min(b / g, Real(1));
          energy += factor * m_scale * (1 - y) * (1 - y) / y;
          const Real fraction =
            std::max(a, b) <= g ? 1 : (g - std::min(a, b)) / std::abs(b - a);
          return factor * m_scale / g * fraction * (1 - 1 / (x * y));
        };
        for (const auto& pair : m_pairs)
        {
          Patch y;
          for (Index i = 0; i < 4; ++i)
            y.col(i) = Y.col(pair.nodes[i]);
          const auto& x = pair.x;
          const auto& a = pair.a;
          const Weights b = pair.closest(y);
          const Vec u = x * a, v = y * b;
          const Real A = u.squaredNorm(), B = v.squaredNorm();
          if (!(A > 0 && B > 0) || (!pair.separate(y, u) && !pair.separate(x, v)))
            return false;
          if (std::min(A, B) >= g)
            continue;
          // The two fixed-weight works bracket B - A. Interpolate to exact work.
          const Real da = std::max(Real(0), (y * a).squaredNorm() - B);
          const Real db = std::max(Real(0), (x * b).squaredNorm() - A);
          const Real t = da + db > 0 ? da / (da + db) : Real(0.5);
          const Patch force = secant(A, B, 1) * (x + y) *
            ((1 - t) * a * a.transpose() + t * b * b.transpose());
          for (Index i = 0; i < 4; ++i)
            r.col(pair.nodes[i]) += force.col(i);
        }
        for (Index i : m_mirror)
        {
          const Real a = 2 * X(1, i), b = 2 * Y(1, i);
          if (!(b > 0))
            return false;
          if (std::min(a, b) < m_gap)
            r(1, i) += 2 * (a + b) * secant(a * a, b * b, Real(0.5));
        }
        return true;
      }

    private:
      Real m_bound, m_gap, m_scale;
      IndexVector m_nodes, m_mirror;
      std::vector<Feature> m_features;
      std::vector<Pair> m_pairs;
  };
}

#endif
