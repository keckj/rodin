/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include <boost/geometry.hpp>
#include <boost/geometry/index/rtree.hpp>
#include <fstream>
#include <iomanip>
#include <random>
#include "Entry.h"
#include "BallContact.h"

namespace FreeSurface
{
  namespace bg = boost::geometry;
  namespace bi = bg::index;
  using Point3 = bg::model::point<Real, 3, bg::cs::cartesian>;
  using Box3 = bg::model::box<Point3>;
  using Tree = bi::rtree<std::pair<Box3, Index>, bi::quadratic<16>>;

  /// @returns A Cartesian point with coordinates @p x.
  static Point3 point(const Vec& x)
  {
    return {x[0], x[1], x[2]};
  }

  /// @returns Bounding boxes of @p elements in @p x, enlarged by @p pad.
  static Tree boxes(const Points& x, const auto& elements, Real pad = 0)
  {
    std::vector<Tree::value_type> entries;
    for (const auto& t : elements)
    {
      Vec a = x[t[0]], b = a;
      for (Index i : t)
      {
        a = a.cwiseMin(x[i]);
        b = b.cwiseMax(x[i]);
      }
      entries.emplace_back(
        Box3(point(a - Vec::Constant(pad)), point(b + Vec::Constant(pad))),
        entries.size());
    }
    return Tree(entries.begin(), entries.end());
  }

  /// @returns Vertices of piercing triangles in @p skin at @p x. Stop immediately for a @p material skin.
  static IndexSet pierced(const Points& x, const std::vector<Tri>& skin, bool material)
  {
    IndexSet cut;
    // Open edge and open triangle. Ignore coincident endpoints to
    // barycentric roundoff on neighbouring water faces.
    const Real eps = material ? 0 : 1.e-10;
    const Tree tree = boxes(x, skin);
    const auto pierces = [&](Tri s, Tri t) {
      const Vec a = x[t[0]], e = x[t[1]] - a, f = x[t[2]] - a;
      for (Index k = 0; k < 3; ++k)
      {
        if (!material &&
          (std::ranges::find(t, s[k]) != t.end() ||
            std::ranges::find(t, s[(k + 1) % 3]) != t.end()))
          continue;
        const Vec v = x[s[(k + 1) % 3]] - x[s[k]], w = x[s[k]] - a;
        const Vec h = v.cross(f), g = w.cross(e);
        const Real d = e.dot(h);
        if (!d)
          continue;
        const Real u = w.dot(h) / d, r = v.dot(g) / d, l = f.dot(g) / d;
        if (u > eps && r > eps && u + r < 1 - eps && l > eps && l < 1 - eps)
          return true;
      }
      return false;
    };
    for (const auto& [box, i] : tree)
    {
      for (auto it = tree.qbegin(bi::intersects(box)); it != tree.qend(); ++it)
      {
        const Index j = it->second;
        if (i >= j)
          continue;
        const auto s = skin[i], t = skin[j];
        if (material && std::ranges::any_of(s, [&](Index k) {
              return std::ranges::find(t, k) != t.end();
            }))
          continue;
        if (pierces(s, t) || pierces(t, s))
        {
          if (material)
            Alert::Exception() << "Skin piercing " << i << " / " << j << Alert::Raise;
          cut.insert(s.begin(), s.end());
          cut.insert(t.begin(), t.end());
        }
      }
    }
    return cut;
  }

  void checkSkin(const Body& ball, const Field& X)
  {
    Points x;
    for (Index i = 0; i < X.cols(); ++i)
    {
      if (!(X(1, i) >= 0))
        Alert::Exception() << "Crossed the reflection plane." << Alert::Raise;
      x.push_back(X.col(i));
    }
    pierced(x, ball.skin, true);
  }

  IndexSet Basin::crossings() const
  {
    return pierced(x, surface, false);
  }

  void Basin::sweep(const Field& u, Real dt, Vec centre, Vec U)
  {
    centre.y() = 0;
    penetration = 0;
    // Each plane touches the moved face at the closest point of the
    // closed triangle. Retain the old planes during nonlinear refinement.
    constexpr Real tolerance = 1.e-4; // Fraction of pitch.
    BallContact::Pair pair;
    pair.split = 1;
    for (const auto& f : surface)
    {
      BallContact::Patch z;
      z << centre, x[f[0]], x[f[1]], x[f[2]];
      BallContact::Patch change;
      change << U, u.col(f[0]), u.col(f[1]), u.col(f[2]);
      change *= dt;
      const Real reach = 1 + h + 2 * change.colwise().norm().maxCoeff();
      if ((z * pair.closest(z)).squaredNorm() > reach * reach)
        continue;
      for (Index i : f)
        held.insert(i);
      // Sample intermediate configurations as well as the endpoint to
      // catch closing and reopening within one step.
      for (Index k = stations; k > 0; --k)
      {
        const Real fraction = Real(k) / stations;
        const BallContact::Patch trial = z + fraction * change;
        const auto weights = pair.closest(trial);
        const Vec a = -trial * weights;
        const Real gap = a.norm() - 1;
        penetration = std::max(penetration, -gap);
        if (gap >= -tolerance * h)
          continue;
        const Vec normal = a.normalized();
        const Real offset = (-normal.dot(z * weights) - 1) / fraction;
        trace.push_back({f, {0, 0, 0}, -weights.tail<3>(), Vec::UnitX(), normal, offset});
        break;
      }
    }
  }

  Real Basin::check(const Points& start, Gap action)
  {
    if (!obstacle)
      return 0;
    if (solid)
      return mortar(start, x, end, 1, action);
    const bool project = action == Gap::Project;
    BallContact::Pair pair;
    pair.split = 1;
    Real peak = 0;
    for (const auto& f : surface)
    {
      if (!held.count(f[0]) && project)
        continue;
      BallContact::Patch z;
      z << *obstacle, x[f[0]], x[f[1]], x[f[2]];
      const auto w = pair.closest(z);
      const Vec r = -z * w;
      const Real depth = 1 - r.norm();
      peak = std::max(peak, depth);
      if (action == Gap::Record && depth >= -h)
      {
        leaks << interval << ',' << f[0] << ',' << f[1] << ',' << f[2] << ",-1,"
              << -radius * depth << ',' << radius * std::max(Real(0), depth) << '\n';
      }
      if (!project || depth <= 0)
        continue;
      Tensor B;
      for (Index k = 0; k < 3; ++k)
      {
        B.col(k) = -w[k + 1] * r.normalized();
        for (Index j = 0; j < 3; ++j)
        {
          if (fixed(f[k], j))
            B(j, k) = 0;
        }
      }
      if (B.squaredNorm() > 0)
      {
        for (Index k = 0; k < 3; ++k)
          x[f[k]] += depth * B.col(k) / B.squaredNorm();
      }
    }
    return peak;
  }

  bool Trace::coincides(const Trace& other) const
  {
    constexpr Real coincident = 1.e-9; // Scaled coordinates and barycentric weights.
    const auto same = [](Tri p, Vec a, Tri q, Vec b) {
      for (Index i = 0; i < 3; ++i)
      {
        Real r = a[i];
        for (Index j = 0; j < 3; ++j)
        {
          if (p[i] == q[j])
            r -= b[j];
        }
        if (std::abs(r) > coincident)
          return false;
      }
      return true;
    };
    return (normal - other.normal).squaredNorm() < coincident * coincident &&
      std::abs(offset - other.offset) < coincident &&
      same(water, hat, other.water, other.hat) &&
      same(face, weight, other.face, other.weight);
  }

  void Basin::contact(const Field& u, Real dt, const Field& X, Index firstCut)
  {
    penetration = 0;
    skinStart = X;
    Points y = x;
    for (Index k = stations; k > 0; --k)
    {
      const Real s = Real(k) / stations;
      for (Index i : mobile)
        y[i] = x[i] + s * dt * u.col(i);
      penetration =
        std::max(penetration, mortar(x, y, X + s * (end - X), s, Gap::Cut, firstCut));
      if (penetration > gapTolerance * h)
        break;
    }
  }

  Real Basin::mortar(const Points& start, const Points& y, const Field& Y, Real fraction,
    Gap action, Index firstCut)
  {
    // The projected overlap polygon has only three kinds of vertices.
    // The signed height is affine there, so one of these witnesses
    // attains its minimum. Add only the deepest cut for each pair.
    Points positions(Y.cols());
    for (Index i = 0; i < positions.size(); ++i)
      positions[i] = Y.col(i);
    const auto& skin = solid->skin;
    const Bridge* film = action == Gap::Touch ? bridge : nullptr;
    const Tree tree = boxes(positions, skin, film ? std::max(h / 4, film->reach) : h / 4);
    Real peak = 0;
    for (const auto& f : surface)
    {
      Tensor a;
      for (Index j = 0; j < 3; ++j)
        a.col(j) = y[f[j]];
      const Box3 box(point(a.rowwise().minCoeff()), point(a.rowwise().maxCoeff()));
      const Vec up = (a.col(1) - a.col(0)).cross(a.col(2) - a.col(0)).normalized();
      Real deepest = 0;
      Optional<Trace> touch;
      Real distance = film ? film->reach : gapTolerance * h;
      Tensor shift = Tensor::Zero();
      for (auto it = tree.qbegin(bi::intersects(box)); it != tree.qend(); ++it)
      {
        if (action == Gap::Cut)
        {
          for (Index i : f)
            held.insert(i);
        }
        const auto& t = skin[it->second];
        Tensor b;
        for (Index j = 0; j < 3; ++j)
          b.col(j) = Y.col(t[j]);
        const Vec down = (b.col(1) - b.col(0)).cross(b.col(2) - b.col(0)).normalized();
        if (down.dot(up) >= 0)
          continue;
        const Vec n = (down - up).normalized();
        Vec hat, weight, axis;
        Real gap = std::numeric_limits<Real>::infinity();
        // Lines parallel to n intersecting both facets. For a missed
        // feature use the normal to the feature pair at first contact.
        const auto witness = [&](Vec p, Vec q, Vec normal) {
          constexpr Real roundoff = 1.e-10;
          if (p.minCoeff() < -roundoff || q.minCoeff() < -roundoff)
            return;
          const Real g = n.dot(a * p - b * q);
          if (g >= gap)
            return;
          gap = g;
          hat = p;
          weight = q;
          axis = normal.dot(n) < 0 ? -normal : normal;
        };
        const auto coordinates = [&](const Tensor& u, const Tensor& v) {
          Tensor M;
          M << u.col(1) - u.col(0), u.col(2) - u.col(0), n;
          Tensor C = M.inverse() * (v.colwise() - u.col(0));
          C.row(2) = C.row(1);
          C.row(1) = C.row(0);
          C.row(0) = Vector::Ones(3).transpose() - C.row(1) - C.row(2);
          return C;
        };
        const Tensor P = coordinates(a, b), Q = coordinates(b, a);
        for (Index j = 0; j < 3; ++j)
        {
          witness(P.col(j), Vec::Unit(j), -up);
          witness(Vec::Unit(j), Q.col(j), down);
          const Index k = (j + 1) % 3;
          for (Index l = 0; l < 3; ++l)
          {
            if (Q(l, j) * Q(l, k) >= 0)
              continue;
            // Coplanar reflection edges can appear to cross in projection
            // through roundoff. Their cross product is the fixed y direction,
            // with zero normal mobility. Keep the vertex witnesses instead.
            if (action == Gap::Touch && a(1, j) == 0 && a(1, k) == 0 &&
              b(1, (l + 1) % 3) == 0 && b(1, (l + 2) % 3) == 0)
              continue;
            const Real s = Q(l, j) / (Q(l, j) - Q(l, k));
            const Vec p = (1 - s) * Vec::Unit(j) + s * Vec::Unit(k);
            const Vec edge =
              (a.col(k) - a.col(j)).cross(b.col((l + 2) % 3) - b.col((l + 1) % 3));
            if (action == Gap::Touch && !edge.squaredNorm())
              continue;
            witness(p, Q * p, edge.normalized());
          }
        }
        if (!std::isfinite(gap))
          continue;
        if (action == Gap::Touch)
        {
          // A finite bridge acts along the segment joining the witnesses.
          // Keep the original geometric tolerance on the penetration side.
          if (film)
          {
            if (gap < -gapTolerance * h || !film->admits(t, n, gap))
              continue;
            axis = n;
          }
          if (std::abs(gap) <= distance)
          {
            distance = std::abs(gap);
            touch = Trace{f, t, hat, weight, axis, 0};
          }
          continue;
        }
        const Real depth = axis.dot(b * weight - a * hat);
        // On a folded surface a remote back face can project onto the
        // same patch. Discard it only with a separating axis throughout
        // the sweep. Each of the nine vertex differences is linear in time.
        if (depth > gapTolerance * h)
        {
          const auto separate = [&](Vec d) {
            if (d.dot(n) < 0)
              d = -d;
            const Real margin = gapTolerance * h * d.norm();
            if ((b.transpose() * d).minCoeff() - (a.transpose() * d).maxCoeff() <= margin)
              return false;
            for (Index i : f)
            {
              for (Index j : t)
              {
                if (d.dot(skinStart.col(j) - start[i]) <= margin)
                  return false;
              }
            }
            return true;
          };
          bool apart = separate(down) || separate(up);
          for (Index i = 0; i < 3 && !apart; ++i)
          {
            const Vec edge = a.col((i + 1) % 3) - a.col(i);
            for (Index j = 0; j < 3 && !apart; ++j)
              apart = separate(edge.cross(b.col((j + 1) % 3) - b.col(j)));
          }
          if (apart)
            continue;
        }
        peak = std::max(peak, depth);
        if (action == Gap::Cut)
        {
          if (depth <= gapTolerance * h)
            continue;
          Vec old = Vec::Zero();
          for (Index j = 0; j < 3; ++j)
            old += hat[j] * start[f[j]] - weight[j] * skinStart.col(t[j]);
          const Real offset = axis.dot(old) / fraction;
          // Adjacent triangle pairs share vertices and edges.
          const Trace cut{f, t, hat, weight, axis, offset};
          if (std::none_of(trace.begin() + firstCut, trace.end(),
                [&](const Trace& c) { return cut.coincides(c); }))
            trace.push_back(cut);
        }
        else if (action == Gap::Record)
        {
          leaks << interval << ',' << f[0] << ',' << f[1] << ',' << f[2] << ','
                << it->second << ',' << -radius * depth << ','
                << radius * std::max(Real(0), depth) << '\n';
        }
        else if (action == Gap::Project && depth > deepest)
        {
          Tensor B = axis * hat.transpose();
          for (Index j = 0; j < 3; ++j)
          {
            for (Index d = 0; d < 3; ++d)
            {
              if (fixed(f[j], d))
                B(d, j) = 0;
            }
          }
          if (B.squaredNorm() > 0)
          {
            deepest = depth;
            shift = depth * B / B.squaredNorm();
          }
        }
      }
      if (touch)
        trace.push_back(*touch);
      if (deepest > 0)
      {
        for (Index j = 0; j < 3; ++j)
          x[f[j]] += shift.col(j);
      }
    }
    return peak;
  }
}
