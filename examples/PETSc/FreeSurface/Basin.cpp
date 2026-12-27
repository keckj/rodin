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

  void Basin::resolve(const Field& X, const Vec& centre, Real pitch, bool deep)
  {
    if (!(pitch > 0 && pitch <= h))
      Alert::Exception() << "Expected rim pitch in (0, h]." << Alert::Raise;
    if (!rim.is_open())
    {
      rim.open("rim.csv");
      rim << "step,nodes,cells,surface,new,nearEdges,rmsR,maxR,highest_m,rear_m,"
             "rearX_m,rearY_m,vz_m_s,loss_J\n"
          << std::setprecision(16);
    }

    Points positions(X.cols());
    for (Index i = 0; i < positions.size(); ++i)
      positions[i] = X.col(i);
    const Tree tree = solid ? boxes(positions, solid->skin) : Tree();
    Vec origin = centre;
    origin.y() = 0;
    BallContact::Pair pair;
    pair.split = 1;
    // A band two target spacings wide anticipates contact. Include raised
    // free water even after it has left the neighbourhood of the skin.
    const Real band = 2 * pitch;
    const auto near = [&](const Vec& p, Real pad) {
      if (p.z() >= pitch)
        return true;
      const Real range = band + pad;
      if (!solid)
        return (p - origin).norm() <= 1 + range;
      const Vec r = Vec::Constant(range);
      const Box3 box(point(p - r), point(p + r));
      for (auto it = tree.qbegin(bi::intersects(box)); it != tree.qend(); ++it)
      {
        const auto& t = solid->skin[it->second];
        BallContact::Patch z;
        z << p, positions[t[0]], positions[t[1]], positions[t[2]];
        if ((z * pair.closest(z)).squaredNorm() <= range * range)
          return true;
      }
      return false;
    };

    using Edge = std::array<Index, 2>;
    const Index original = x.size();
    const Real budget = kinetic(velocity), spin = angular(), total = mass.sum();
    const Vec impulse = velocity * mass, first = moment();
    std::vector<IndexVector> cells, faces;
    std::vector<Edge> parents;
    Index count = 0;
    Real sum = 0, maximum = 0;
    for (;;)
    {
      // Count edges with face multiplicity. A structured square of side
      // pitch has a diagonal of sqrt(2) pitches. Allow modest ALE stretch
      // before splitting, to avoid a second level at the first displacement.
      constexpr Real stretch = 1.5;
      std::vector<Edge> todo;
      count = 0;
      sum = maximum = 0;
      for (const Tri& f : surface)
      {
        for (Index j = 0; j < 3; ++j)
        {
          const Index a = f[j], b = f[(j + 1) % 3];
          const Real length = (x[a] - x[b]).norm();
          const bool large = pitch < h && length > stretch * pitch;
          if (!near((x[a] + x[b]) / 2, large ? length / 2 : 0) &&
            std::max(x[a].z(), x[b].z()) < pitch)
            continue;
          if (large)
            todo.push_back({a, b});
          ++count;
          sum += length * length;
          maximum = std::max(maximum, length);
        }
      }
      // Pair the same initial boundary with a second interior spacing.
      // Keep the entire marked edge below the top half-radius and test
      // its midpoint against the cylindrical side and bottom. Include
      // the body diagonal in the spacing of a structured cube.
      if (deep && pitch < h && !interval && todo.empty())
      {
        constexpr Real clearance = 0.5, width = 1.5, depthLimit = 1.75;
        constexpr Real slack = 1.e-12; // Equal diagonals under roundoff.
        const Real diagonal = std::sqrt(3.) * pitch * (1 + slack);
        for (const auto& t : wet)
        {
          for (Index a : t)
          {
            for (Index b : t)
            {
              if (a >= b || std::max(x[a].z(), x[b].z()) > -clearance)
                continue;
              const Vec mid = (x[a] + x[b]) / 2;
              if (mid.head<2>().norm() < width && mid.z() >= -depthLimit &&
                (x[a] - x[b]).norm() > diagonal)
                todo.push_back({a, b});
            }
          }
        }
      }
      if (todo.empty())
        break;
      // Build incidence only on steps which actually subdivide. A split
      // replaces the complete edge star including its exterior triangles.
      if (cells.empty())
      {
        cells.resize(original);
        faces.resize(original);
        for (Index k = 0; k < wet.size(); ++k)
        {
          for (Index i : wet[k])
            cells[i].push_back(k);
        }
        for (Index k = 0; k < surface.size(); ++k)
        {
          for (Index i : surface[k])
            faces[i].push_back(k);
        }
      }
      while (!todo.empty())
      {
        const auto [a, b] = todo.back();
        todo.pop_back();
        // Bisect longer edges first to avoid cutting an ever thinner
        // wedge out of a deep cell. Equal lengths need no propagation.
        Real longest = (x[a] - x[b]).squaredNorm();
        Optional<Edge> prior;
        bool present = false;
        for (Index k : cells[a])
        {
          const Tet& t = wet[k];
          if (std::ranges::find(t, b) == t.end())
            continue;
          present = true;
          for (Index i = 0; i < 4; ++i)
          {
            for (Index j = 0; j < i; ++j)
            {
              const Real length = (x[t[i]] - x[t[j]]).squaredNorm();
              if (length > longest)
              {
                prior = Edge{t[i], t[j]};
                longest = length;
              }
            }
          }
        }
        if (!present)
          continue;
        if (prior)
        {
          todo.push_back({a, b});
          todo.push_back(*prior);
          continue;
        }
        const Index mid = x.size();
        x.emplace_back(Vec((x[a] + x[b]) / 2));
        parents.push_back({a, b});
        const auto split = [&](auto& elements, auto& stars) {
          stars.emplace_back();
          IndexVector retained;
          for (Index k : stars[a])
          {
            auto child = elements[k];
            auto it = std::ranges::find(child, b);
            if (it == child.end())
            {
              retained.push_back(k);
              continue;
            }
            // Keep b on the original cell and a on the appended cell.
            // Replacing a single endpoint preserves the orientation.
            *it = mid;
            *std::ranges::find(elements[k], a) = mid;
            stars[mid].push_back(k);
            for (Index i : child)
            {
              if (i == a)
                retained.push_back(elements.size());
              else
                stars[i].push_back(elements.size());
            }
            elements.push_back(child);
          }
          stars[a] = std::move(retained);
        };
        split(wet, cells);
        split(surface, faces);
      }
    }
    if (!parents.empty())
    {
      velocity.conservativeResize(3, x.size());
      for (Index k = 0; k < parents.size(); ++k)
      {
        const auto [a, b] = parents[k];
        velocity.col(original + k) = (velocity.col(a) + velocity.col(b)) / 2;
      }
      measure();
      // Prolongation integrates P1 momentum exactly. Restore the lumped
      // angular moment under the original kinetic energy bound.
      constexpr Real drift = 1.e-9; // Same scaled accumulation allowance as remesh().
      if (std::abs(total - mass.sum()) > drift || (first - moment()).norm() > drift ||
        (velocity * mass - impulse).norm() > drift)
        Alert::Exception() << "Rim subdivision changed a P1 integral." << Alert::Raise;
      balance(impulse, spin, budget);
    }

    Real peak = low.z();
    Optional<Index> rear;
    for (Index i : mobile)
    {
      peak = std::max(peak, x[i].z());
      if (x[i].x() <= centre.x() && (!rear || x[i].z() > x[*rear].z()))
        rear = i;
    }
    if (!rear)
      Alert::Exception() << "No surface behind the material centre." << Alert::Raise;
    const Index i = *rear;
    constexpr Real joule = shear * radius * radius * radius;
    rim << interval << ',' << x.size() << ',' << wet.size() << ',' << surface.size()
        << ',' << parents.size() << ',' << count << ','
        << (count ? std::sqrt(sum / count) : 0) << ',' << maximum << ',' << peak * radius
        << ',' << x[i].z() * radius << ',' << x[i].x() * radius << ','
        << x[i].y() * radius << ',' << velocity(2, i) * wave << ','
        << (budget - kinetic(velocity)) * joule << std::endl;
    if (!rim)
      Alert::Exception() << "Rim diagnostic output failed." << Alert::Raise;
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

  Real Basin::check(const Points& start, bool project)
  {
    if (!obstacle)
      return 0;
    if (solid)
      return mortar(start, x, end, 1, project ? Gap::Project : Gap::Record);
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
      if (!project && depth >= -h)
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
      penetration = std::max(
        penetration, mortar(x, y, X + s * (end - X), s, Gap::Cut, firstCut));
      if (penetration > gapTolerance * gapPitch)
        break;
    }
  }

  Real Basin::mortar(
    const Points& start, const Points& y, const Field& Y, Real fraction, Gap action,
    Index firstCut)
  {
    // The projected overlap polygon has only three kinds of vertices.
    // The signed height is affine there, so one of these witnesses
    // attains its minimum. Add only the deepest cut for each pair.
    Points positions(Y.cols());
    for (Index i = 0; i < positions.size(); ++i)
      positions[i] = Y.col(i);
    const auto& skin = solid->skin;
    const Tree tree = boxes(positions, skin, h / 4);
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
      Real distance = gapTolerance * gapPitch;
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
        // Coincident normals do not define a projection direction.
        if (trial == Trial::AllOrientations ? down.dot(up) >= 1 : down.dot(up) >= 0)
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
        if (depth > gapTolerance * gapPitch)
        {
          const auto separate = [&](Vec d) {
            if (d.dot(n) < 0)
              d = -d;
            const Real margin = gapTolerance * gapPitch * d.norm();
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
          if (depth <= gapTolerance * gapPitch)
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
