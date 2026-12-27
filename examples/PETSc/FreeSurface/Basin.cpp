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
#include "Columns.h"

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

  void checkSkin(const Body& ball, const Field& X)
  {
    Points x;
    for (Index i = 0; i < X.cols(); ++i)
    {
      if (!(X(1, i) >= 0))
        Alert::Exception() << "Crossed the reflection plane." << Alert::Raise;
      x.push_back(X.col(i));
    }
    const Tree tree = boxes(x, ball.skin);
    const auto pierces = [&](Tri s, Tri t) {
      const Vec a = x[t[0]], e = x[t[1]] - a, f = x[t[2]] - a;
      for (Index k = 0; k < 3; ++k)
      {
        const Vec v = x[s[(k + 1) % 3]] - x[s[k]], w = x[s[k]] - a;
        const Vec h = v.cross(f), g = w.cross(e);
        const Real d = e.dot(h);
        if (!d)
          continue;
        const Real u = w.dot(h) / d, r = v.dot(g) / d, l = f.dot(g) / d;
        if (u > 0 && r > 0 && u + r < 1 && l > 0 && l < 1)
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
        const auto s = ball.skin[i], t = ball.skin[j];
        if (std::ranges::any_of(
              s, [&](Index k) { return std::ranges::find(t, k) != t.end(); }))
          continue;
        if (pierces(s, t) || pierces(t, s))
          Alert::Exception() << "Skin piercing " << i << " / " << j << Alert::Raise;
      }
    }
  }

  IndexMap<Index> Basin::generate(Index n, Points omit)
  {
    // TetGen runs separately on the exterior PLC. Keep each triangular facet.
    Points advected;
    advected.swap(x);
    x.assign(advected.begin(), advected.begin() + n);
    IndexMap<Index> source;
    IndexMap<Index> skin;
    IndexVector ids;
    for (const Tri& s : body.skin)
    {
      for (Index i : s)
      {
        if (!skin.count(i))
        {
          skin.emplace(i, ids.size());
          ids.push_back(i);
        }
      }
    }
    for (Index j = 0; j < 8; ++j)
    {
      Vec p;
      for (Index k = 0; k < 3; ++k)
        p[k] = j & (1 << k) ? high[k] : low[k];
      ids.push_back(x.size());
      x.push_back(p);
    }
    // Anchor the far walls with a coarse grid independent of ball motion.
    constexpr Real pitch = 2;
    const Vec m = ((high - low) / pitch).array().ceil().matrix();
    for (Index i = 0; i <= m[0]; ++i)
    {
      for (Index j = 0; j <= m[1]; ++j)
      {
        for (Index k = 0; k <= m[2]; ++k)
        {
          const Index walls =
            (i == 0 || i == m[0]) + (j == 0 || j == m[1]) + (k == 0 || k == m[2]);
          if (walls == 3 || !walls || (walls == 1 && !j))
            continue;
          ids.push_back(x.size());
          x.push_back(low + (high - low).cwiseProduct(Vec(i, j, k).cwiseQuotient(m)));
        }
      }
    }
    const Tree boundary = boxes(x, body.skin);
    Tree sites;
    const auto insert = [&](const Vec& p, Real spacing) {
      if (std::ranges::find(omit, p) != omit.end())
        return false;
      const Vec d = Vec::Constant(h / 3);
      if (boundary.qbegin(bi::intersects(Box3(point(p - d), point(p + d)))) !=
        boundary.qend())
        return false;
      const auto near = sites.qbegin(bi::nearest(point(p), 1));
      if (near != sites.qend() && (x[near->second] - p).norm() < spacing)
        return false;
      sites.insert({Box3(point(p), point(p)), x.size()});
      ids.push_back(x.size());
      x.push_back(p);
      return true;
    };
    // Retain moving sites first, thinning converging streams. The box
    // anchors above are fixed, including the edges of the mirror plane.
    for (Index i = n; i < advected.size(); ++i)
    {
      const Vec& p = advected[i];
      if (p.x() <= low.x() || p.x() >= high.x() || p.z() <= low.z() ||
        p.z() >= high.z() || p.y() >= high.y() || p.y() < low.y())
        continue;
      if (insert(p, h / 2))
        source.emplace(x.size() - 1, i);
    }
    // Put the fine rows along the initial trajectory and the cavity.
    // Refill holes in the moving grid from the same reference sites.
    // Grade all three spacings to avoid long thin cells on coarse rows.
    const bool shot = high.x() > high.y();
    const Real reach = shot ? 4 : 0;
    std::mt19937 engine(0);
    std::uniform_real_distribution<Real> jitter(-0.15, 0.15);
    const auto axis = [&](Index j, Real start, Real length, Real step) {
      std::vector<Real> grid{start};
      for (Real sign : {-1., 1.})
      {
        Real r = 0;
        while (true)
        {
          r += std::min(pitch, step + std::max(Real(0), r - length) / 2);
          const Real u = start + sign * r;
          if (u < low[j] + step / 2 || u > high[j] - step / 2)
            break;
          grid.push_back(u);
        }
      }
      return grid;
    };
    for (Real k : axis(2, 0, shot ? 1.5 : 1, h))
    {
      const Real dy = std::min(pitch, h + std::max(Real(0), std::abs(k) - 1) / 2);
      for (Real j : axis(1, 0, 1, dy))
      {
        const Real dx = std::min(pitch, dy + std::max(Real(0), j - 1) / 2);
        for (Real i : axis(0, reach, reach + 1, dx))
        {
          Vec p(i + dx * jitter(engine), j == 0 ? 0 : j + dy * jitter(engine),
            k + h * jitter(engine));
          insert(p, advected.size() == n ? 0 : dx);
        }
      }
    }
    std::ofstream out("pool.poly");
    out << std::setprecision(17) << ids.size() << " 3 0 0\n";
    for (Index i = 0; i < ids.size(); ++i)
      out << i << ' ' << x[ids[i]].transpose() << '\n';
    out << body.skin.size() << " 0\n";
    for (const Tri& s : body.skin)
    {
      out << "1\n3 " << skin.at(s[0]) << ' ' << skin.at(s[1]) << ' ' << skin.at(s[2])
          << '\n';
    }
    out << "0\n0\n";
    out.close();
    if (std::system("timeout 5 tetgen -pcYQz pool.poly > tetgen.log 2>&1") != 0)
      Alert::Exception() << "Exterior tetrahedralization failed." << Alert::Raise;
    std::ifstream nodes("pool.1.node"), cells("pool.1.ele");
    const Index supplied = x.size();
    Index count, dim, attr, marker;
    if (!(nodes >> count >> dim >> attr >> marker) || attr || count < ids.size())
      Alert::Exception() << "Unexpected exterior node list." << Alert::Raise;
    for (Index j = 0; j < count; ++j)
    {
      Vec p;
      Index i, tag;
      if (!(nodes >> i >> p[0] >> p[1] >> p[2]) || i != j || (marker && !(nodes >> tag)))
        Alert::Exception() << "Invalid exterior point." << Alert::Raise;
      if (j < ids.size())
      {
        if ((x[ids[j]] - p).norm() > 1.e-12)
          Alert::Exception() << "Exterior point reordered." << Alert::Raise;
      }
      else
      {
        ids.push_back(x.size());
        x.push_back(p);
      }
    }
    // With -c the hull is filled on both sides. Flood the exterior from
    // the box corner without crossing a material facet.
    if (!(cells >> count >> dim >> attr) || dim != 4)
      Alert::Exception() << "Invalid exterior grid." << Alert::Raise;
    std::vector<Tet> all(count);
    UnorderedMap<Tri, Index> face;
    std::vector<IndexVector> adjacent(count);
    std::vector<bool> outside(count);
    IndexVector stack;
    for (Tri s : body.skin)
    {
      std::sort(s.begin(), s.end());
      face.emplace(s, count);
    }
    for (Index i = 0; i < count; ++i)
    {
      Index id;
      if (!(cells >> id) || id != i)
        Alert::Exception() << "Invalid exterior cell." << Alert::Raise;
      Tet& t = all[i];
      for (Index& k : t)
      {
        if (!(cells >> k))
          Alert::Exception() << "Incomplete exterior cell." << Alert::Raise;
        k = ids.at(k);
        if (k == n)
          stack.push_back(i);
      }
      cells.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
      for (Index j = 0; j < 4; ++j)
      {
        Tri s{t[j], t[(j + 1) % 4], t[(j + 2) % 4]};
        std::sort(s.begin(), s.end());
        auto [it, inserted] = face.emplace(s, i);
        if (!inserted && it->second != count)
        {
          adjacent[i].push_back(it->second);
          adjacent[it->second].push_back(i);
        }
      }
    }
    background.clear();
    while (!stack.empty())
    {
      const Index i = stack.back();
      stack.pop_back();
      if (outside[i])
        continue;
      outside[i] = true;
      background.push_back(all[i]);
      for (Index j : adjacent[i])
        stack.push_back(j);
    }
    // Check the exterior against the actual, unsplit material facets.
    for (const Tet& t : background)
    {
      for (Index j = 0; j < 4; ++j)
      {
        Tri s{t[j], t[(j + 1) % 4], t[(j + 2) % 4]};
        if (s[0] >= n || s[1] >= n || s[2] >= n)
          continue;
        std::sort(s.begin(), s.end());
        auto it = face.find(s);
        if (it != face.end() && it->second == count)
          face.erase(it);
      }
    }
    for (Tri s : body.skin)
    {
      std::sort(s.begin(), s.end());
      if (!face.count(s))
        continue;
      // TetGen can split a skin edge on the mirror even with -Y.
      // Retry without the nearest movable mirror site. Never split the skin.
      constexpr Index retries = 4; // Bound the extra tetrahedralizations per fit.
      for (Index j = supplied; j < x.size() && omit.size() < retries; ++j)
      {
        if (x[j].y() != 0)
          continue;
        const auto mirror = bi::satisfies(
          [&](const auto& site) { return x[site.second].y() == 0; });
        const auto it = sites.qbegin(mirror && bi::nearest(point(x[j]), 1));
        if (it != sites.qend())
        {
          omit.push_back(x[it->second]);
          x.swap(advected);
          return generate(n, std::move(omit));
        }
      }
      Alert::Exception() << "Lost a skin triangle." << Alert::Raise;
    }
    IndexVector image(x.size());
    for (const Tet& t : background)
    {
      for (Index i : t)
        image[i] = 1;
    }
    IndexMap<Index> kept;
    Index size = n;
    for (Index i = n; i < x.size(); ++i)
    {
      if (image[i])
      {
        if (auto it = source.find(i); it != source.end())
          kept.emplace(size, it->second);
        image[i] = size;
        x[size++] = x[i];
      }
    }
    x.resize(size);
    for (Tet& t : background)
    {
      for (Index& i : t)
      {
        if (i >= n)
          i = image[i];
      }
    }
    anchor = x;
    ++fits;
    return kept;
  }

  /// @returns Negative volume fraction for the four affine values @p d.
  static Real fraction(std::array<Real, 4> d)
  {
    std::sort(d.begin(), d.end());
    const auto [a, b, c, e] = d;
    if (a >= 0)
      return 0;
    if (e <= 0)
      return 1;
    if (b >= 0)
      return (-a / (b - a)) * (-a / (c - a)) * (-a / (e - a));
    if (c <= 0)
      return 1 - (e / (e - a)) * (e / (e - b)) * (e / (e - c));
    const Real u = a / (a - c), v = a / (a - e), w = b / (b - c), z = b / (b - e);
    return u * v + (1 - u) * w * v + (1 - v) * w * z;
  }

  Basin::Basin(const Body& solid, const Field& X, Real spacing, Real offset, Vec a, Vec b)
    : body(solid),
      h(spacing),
      film(offset),
      low(a),
      high(b),
      volume(-a.z() * (b.x() - a.x()) * (b.y() - a.y())),
      scale(1),
      raw(0),
      transfer(0),
      fits(0)
  {
    for (Index i = 0; i < X.cols(); ++i)
      x.push_back(X.col(i));
    generate(X.cols());
    for (const auto& t : body.cells)
    {
      const auto [i, j, k, l] = t;
      volume -= edges(x, t).determinant() *
        fraction({x[i].z(), x[j].z(), x[k].z(), x[l].z()}) / 6;
    }
    phi.resize(x.size());
    for (Index i = 0; i < x.size(); ++i)
      phi[i] = x[i].z();
    cut();
    velocity = Field::Zero(3, x.size());
  }

  void Basin::cut(const Columns* flux)
  {
    const Index n = x.size();
    Vector d = phi;
    std::vector<Real> volumes;
    // Fine solid cells can be much smaller than the accumulated tank
    // volume. Keep guard digits in this geometric closure check.
    long double total = 0;
    for (const auto& t : background)
    {
      const Real v = edges(x, t).determinant() / 6;
      if (!(v > 0))
        Alert::Exception() << "Nonpositive background." << Alert::Raise;
      volumes.push_back(v);
      total += v;
    }
    for (const auto& t : body.cells)
      total += edges(x, t).determinant() / 6;
    if (std::abs(total - (high - low).prod()) > tolerance)
      Alert::Exception() << "Open exterior, volume " << total << Alert::Raise;
    IndexSet skin;
    for (const auto& s : body.skin)
    {
      for (Index i : s)
        skin.insert(i);
    }
    for (Index i : skin)
      d[i] -= film;
    // Snap near-zero samples before root finding. They stay zero throughout
    // this fit. Repeat if a shifted sample would round onto an endpoint.
    constexpr Real snap = 0.01; // In local pitches, protects tiny child cells.
    constexpr Index limit = 64; // Enough halvings for double precision.
    shift = 0;
    if (flux)
      flux->fit(*this, d, snap * h, tolerance, limit);
    for (Index pass = 0; !flux && pass <= n; ++pass)
    {
      for (Real& v : d)
      {
        if (std::abs(v) < snap * h)
          v = 0;
      }
      const auto error = [&](Real delta) {
        const auto f = [&](Index i) { return d[i] == 0 ? 0 : d[i] + delta; };
        Real sum = 0;
        for (Index i = 0; i < background.size(); ++i)
        {
          const auto [a, b, c, e] = background[i];
          if (f(a) >= 0 && f(b) >= 0 && f(c) >= 0 && f(e) >= 0)
            continue;
          if (f(a) <= 0 && f(b) <= 0 && f(c) <= 0 && f(e) <= 0)
            sum += volumes[i];
          else
            sum += volumes[i] * fraction({f(a), f(b), f(c), f(e)});
        }
        return sum - volume;
      };
      Real lo = -d.maxCoeff(), hi = -d.minCoeff(), delta = 0;
      for (Index i = 0; i < limit; ++i)
      {
        const Real e = error(delta);
        if (std::abs(e) < tolerance / 2)
          break;
        (e > 0 ? lo : hi) = delta;
        delta = (lo + hi) / 2;
      }
      shift += delta;
      bool done = true;
      for (Real& v : d)
      {
        if (v != 0)
        {
          v += delta;
          done &= std::abs(v) >= snap * h;
        }
      }
      if (done)
        break;
    }
    phi.array() += shift;
    wet.clear();
    dry.clear();
    contact.clear();
    surface.clear();
    trace.clear();
    using Edge = std::array<Index, 2>;
    UnorderedMap<Edge, Index> intersections;
    std::vector<Trace> parent;
    // Successive edge bisection in lexicographic order induces the same
    // diagonals on both sides of each face, including a cut material face.
    const auto split = [&]<size_t N>(std::array<Index, N> t, auto emit) {
      auto order = t;
      std::sort(order.begin(), order.end());
      std::array<std::array<Index, N>, 8> parts{t};
      Index size = 1;
      for (Index a = 0; a < N; ++a)
      {
        for (Index b = a + 1; b < N; ++b)
        {
          const Index i = order[a], j = order[b];
          if (d[i] * d[j] >= 0)
            continue;
          auto [it, fresh] = intersections.emplace(Edge{i, j}, x.size());
          if (fresh)
          {
            const Real r = d[i] / (d[i] - d[j]);
            parent.push_back({x.size(), i, j, r, Vec::Zero()});
            x.push_back((1 - r) * x[i] + r * x[j]);
          }
          const Index end = size;
          for (Index k = 0; k < end; ++k)
          {
            auto& s = parts[k];
            const auto u = std::ranges::find(s, i), v = std::ranges::find(s, j);
            if (u == s.end() || v == s.end())
              continue;
            parts[size] = s;
            parts[size++][u - s.begin()] = it->second;
            *v = it->second;
          }
        }
      }
      for (Index k = 0; k < size; ++k)
      {
        const auto& s = parts[k];
        emit(s, std::ranges::any_of(s, [&](Index i) { return i < n && d[i] < 0; }));
      }
    };
    minimum = std::numeric_limits<Real>::max();
    depth = 0;
    for (const auto& t : background)
    {
      split(t, [&](Tet s, bool water) {
        const Real jac = edges(x, s).determinant();
        if (!(jac > 0))
          Alert::Exception() << "Nonpositive cut determinant " << jac << Alert::Raise;
        minimum = std::min(minimum, jac);
        (water ? wet : dry).push_back(s);
        if (!water)
          return;
        Tri f;
        Index count = 0;
        for (Index i : s)
        {
          if (i >= n || d[i] == 0)
            f[count++] = i;
        }
        if (count == 3)
        {
          surface.push_back(f);
          for (Index i : f)
            depth = std::max(depth, -x[i].z());
        }
      });
    }
    mass = Vector::Zero(x.size());
    for (const auto& t : wet)
    {
      const Real m = rho * edges(x, t).determinant() / 24;
      for (Index i : t)
        mass[i] += m;
    }
    if (std::abs(mass.sum() / rho - volume) > tolerance)
      Alert::Exception() << "Water volume defect." << Alert::Raise;
    area = width = 0;
    IndexMap<Vec> normal;
    for (const auto& s : body.skin)
    {
      split(s, [&](Tri t, bool water) {
        if (!water)
          return;
        contact.push_back(t);
        const Vec a = (x[t[1]] - x[t[0]]).cross(x[t[2]] - x[t[0]]) / 2;
        for (Index i : t)
          normal.try_emplace(i, Vec::Zero()).first->second += a;
        area += a.norm();
        width += std::abs(a.z());
      });
    }
    cuts.clear();
    for (const auto& l : parent)
    {
      if (skin.count(l.i) && skin.count(l.j))
        cuts.push_back(l);
    }
    IndexSet active;
    for (const Tri& s : contact)
    {
      for (Index i : s)
      {
        if (!active.insert(i).second)
          continue;
        Trace l = i < n ? Trace{i, i, i, 0, Vec::Zero()} : parent.at(i - n);
        l.normal = normal.at(i);
        if (x[i].y() == 0)
          l.normal.y() = 0;
        if (!(l.normal.squaredNorm() > 0 && mass[i] > 0))
          Alert::Exception() << "Degenerate wet trace." << Alert::Raise;
        l.normal.normalize();
        trace.push_back(l);
      }
    }
  }

  /// Barycentric weights on a donor tetrahedron, face or vertex.
  struct Stencil
  {
    Tet nodes;
    std::array<Real, 4> weights;

    /// @returns The P1 velocity at the sample in @p mesh.
    Vec operator()(const Basin& mesh) const
    {
      Vec u = Vec::Zero();
      for (Index i = 0; i < 4; ++i)
        u += weights[i] * mesh.velocity.col(nodes[i]);
      return u;
    }
  };

  /// @returns The donor of @p p in @p grid on @p cells with coordinates @p x, or empty outside.
  static Optional<Stencil> sample(
    const Tree& grid, const std::vector<Tet>& cells, const Points& x, const Vec& p)
  {
    constexpr Real eps = 1.e-10; // Allow roundoff on shared facets.
    for (auto it = grid.qbegin(bi::intersects(point(p))); it != grid.qend(); ++it)
    {
      const auto& t = cells[it->second];
      const Vec r = edges(x, t).inverse() * (p - x[t[0]]);
      if (r.minCoeff() < -eps || r.sum() > 1 + eps)
        continue;
      return Stencil{t, {1 - r.sum(), r[0], r[1], r[2]}};
    }
    return {};
  }

  /// @returns The closest donor on @p faces in @p mesh to @p p, using @p tree for lower bounds.
  static Stencil closest(
    const Basin& mesh, const std::vector<Tri>& faces, const Tree& tree, const Vec& p)
  {
    Real best = std::numeric_limits<Real>::infinity();
    Stencil donor{};
    const Point3 q = point(p);
    for (auto it = tree.qbegin(bi::nearest(q, tree.size())); it != tree.qend(); ++it)
    {
      if (bg::comparable_distance(q, it->first) > best)
        break;
      const auto [i, j, k] = faces[it->second];
      const Vec a = mesh.x[i], b = mesh.x[j] - a, c = mesh.x[k] - a, d = p - a;
      const Vec n = b.cross(c);
      const auto test = [&](Real s, Real t) {
        const Real dist = (d - s * b - t * c).squaredNorm();
        if (dist < best)
        {
          best = dist;
          donor = {{i, j, k, k}, {1 - s - t, s, t, 0}};
        }
      };
      const Real s = d.cross(c).dot(n) / n.squaredNorm(),
                 t = b.cross(d).dot(n) / n.squaredNorm();
      if (s >= 0 && t >= 0 && s + t <= 1)
        test(s, t);
      else
      {
        const auto along = [](const Vec& r, const Vec& v) {
          return std::clamp(r.dot(v) / v.squaredNorm(), Real(0), Real(1));
        };
        test(along(d, b), 0);
        test(0, along(d, c));
        const Real r = along(d - b, c - b);
        test(1 - r, r);
      }
    }
    return donor;
  }


  /// Transfer the mass of @p old through @p flux to @p pool, preserving the sites in @p kept.
  static void remap(Basin& pool, const Basin& old, const Columns& flux,
    const IndexMap<Index>& kept)
  {
    const Index n = pool.x.size(), m = old.x.size();
    const auto& x = pool.x;
    const auto& y = flux.image;
    const auto& source = flux.source;
    const Field dest = flux.portions(pool, x);
    const Tree water = boxes(x, pool.wet, 1.e-12); // Same padding as for scalar samples.
    std::vector<Optional<Stencil>> shapes(m);
    for (const auto& [j, i] : kept)
    {
      if (pool.mass[j] && old.mass[i])
        shapes[i] = Stencil{{j}, {1}};
    }
    for (Index i = 0; i < m; ++i)
    {
      if (old.mass[i] && !shapes[i])
        shapes[i] = sample(water, pool.wet, x, y[i]);
    }

    // The three rows give x and z momentum and the y moment. The
    // transpose gives rigid velocities with blocked wall normals removed.
    const auto axes = [&](Index j) {
      Tensor B = Tensor::Zero();
      if (x[j].x() != pool.low.x() && x[j].x() != pool.high.x())
        B.col(0) = Vec(1, 0, x[j].z());
      if (x[j].z() != pool.low.z() && x[j].z() != pool.high.z())
        B.col(2) = Vec(0, 1, -x[j].x());
      return B;
    };
    Field free = Field::Zero(3, n), rigid = free;
    Real minimum = 0, deviation = 0;
    for (Index k = 0; k < source.cols(); ++k)
    {
      const auto supply = source.col(k), demand = dest.col(k);
      Vector left = supply, need = demand;
      Field impulse = Field::Zero(3, n);
      const auto send = [&](Index i, Index j, Real amount) {
        const Real flow = std::min({amount, left[i], need[j]});
        if (flow <= 0)
          return;
        impulse.col(j) += flow * old.velocity.col(i);
        left[i] -= flow;
        need[j] -= flow;
      };
      // Lumped P1 overlap. Integrate at moving donor vertices, with
      // priority to retained sites, up to each fitted star's capacity.
      for (const auto& [j, i] : kept)
        send(i, j, supply[i]);
      for (Index i = 0; i < m; ++i)
      {
        if (!left[i] || !shapes[i])
          continue;
        const auto& [nodes, weight] = *shapes[i];
        for (Index r = 0; r < 4; ++r)
          send(i, nodes[r], supply[i] * weight[r]);
      }
      // The material image and the recut mesh need not coincide.
      // Complete the exchange from the closest supply in this patch.
      Tree donors;
      for (Index i = 0; i < m; ++i)
      {
        if (left[i] > 0)
          donors.insert({Box3(point(y[i]), point(y[i])), i});
      }
      for (Index j = 0; j < n; ++j)
      {
        while (need[j] > 0 && !donors.empty())
        {
          const auto entry = *donors.qbegin(bi::nearest(point(x[j]), 1));
          const Index i = entry.second;
          send(i, j, left[i]);
          if (!left[i])
            donors.remove(entry);
        }
      }
      if ((left.sum() + need.sum()) / rho > Basin::tolerance)
        Alert::Exception() << "Unbalanced mass exchange." << Alert::Raise;

      Vec target = Vec::Zero(), projected = target, sampled = target;
      Real energy = 0;
      for (Index i = 0; i < m; ++i)
      {
        if (supply[i])
        {
          const Vec p = supply[i] * old.velocity.col(i);
          energy += supply[i] * old.velocity.col(i).squaredNorm() / 2;
          target += Vec(p.x(), p.z(), y[i].z() * p.x() - y[i].x() * p.z());
        }
      }
      Tensor gram = Tensor::Zero();
      for (Index j = 0; j < n; ++j)
      {
        if (!demand[j])
          continue;
        const Tensor B = axes(j);
        for (Index r = 0; r < 3; ++r)
        {
          if (x[j][r] == pool.low[r] || x[j][r] == pool.high[r])
            impulse(r, j) = 0;
        }
        projected += B * impulse.col(j);
        sampled += demand[j] * (B * pool.velocity.col(j));
        gram += demand[j] * B * B.transpose();
      }
      const auto factor = gram.ldlt();
      if (factor.info() != Eigen::Success || factor.vectorD().minCoeff() <= 0)
        Alert::Exception() << "Singular column inertia." << Alert::Raise;
      const Vec a = factor.solve(target), b = factor.solve(projected),
                c = factor.solve(sampled);
      minimum += target.dot(a) / 2;
      // Remove the rigid part of both approximations. The line from
      // the lumped overlap to the characteristic sample now changes
      // neither linear nor angular momentum in this patch.
      Real quadratic = 0, linear = 0, excess = target.dot(a) / 2 - energy;
      Field correction(3, n);
      for (Index j = 0; j < n; ++j)
      {
        if (!demand[j])
          continue;
        const Tensor B = axes(j);
        const Vec u = impulse.col(j) / demand[j] - B.transpose() * b;
        const Vec du = pool.velocity.col(j) - B.transpose() * c - u;
        impulse.col(j) = u;
        correction.col(j) = du;
        quadratic += demand[j] * du.squaredNorm() / 2;
        linear += demand[j] * du.dot(u);
        excess += demand[j] * u.squaredNorm() / 2;
        rigid.col(j) += demand[j] * (B.transpose() * a);
      }
      Real alpha = 1;
      if (quadratic > 0 && quadratic + linear + excess > 0)
      {
        const Real disc = linear * linear - 4 * quadratic * excess;
        // If the whole segment exceeds the budget, take its minimum.
        alpha = std::clamp((std::sqrt(std::max(Real(0), disc)) - linear) /
            (2 * quadratic), Real(0), Real(1));
      }
      for (Index j = 0; j < n; ++j)
      {
        if (!demand[j])
          continue;
        const Vec v = impulse.col(j) + alpha * correction.col(j);
        deviation += demand[j] * v.squaredNorm() / 2;
        free.col(j) += demand[j] * v;
      }
    }
    // Orthogonal on each patch. Merging patch velocities at a vertex
    // can only decrease this upper bound on the final kinetic energy.
    const Real budget = old.kinetic(old.velocity);
    const Real available = budget - minimum;
    if (available < -Basin::allowance)
      Alert::Exception() << "Infeasible angular exchange." << Alert::Raise;
    pool.scale = deviation > 0 ?
      std::sqrt(std::clamp(available / deviation, Real(0), Real(1))) : 1;
    pool.velocity = rigid + pool.scale * free;
    for (Index j = 0; j < n; ++j)
    {
      if (pool.mass[j])
        pool.velocity.col(j) /= pool.mass[j];
    }
    pool.transfer = pool.kinetic(pool.velocity) - budget;
  }

  void Basin::move(const Field& X, Real dt, bool conservative)
  {
    Basin old = *this;
    x.resize(phi.size());
    const Tree free = boxes(old.x, old.surface);
    IndexMap<Index> kept;
    bool rebuild = false;
    // Wet sites follow the water. Extend its velocity across the
    // surface only in the same band as the level set transport.
    for (Index i = X.cols(); i < x.size(); ++i)
    {
      Vec u = old.velocity.col(i);
      if (!old.mass[i] && std::abs(phi[i]) < 3 * h)
        u = closest(old, old.surface, free, x[i])(old);
      for (Index j = 0; j < 3; ++j)
      {
        if (x[i][j] == low[j] || x[i][j] == high[j])
          u[j] = 0;
      }
      x[i] += dt * u;
      kept.emplace(i, i);
    }
    for (Index i = 0; i < X.cols(); ++i)
    {
      x[i] = X.col(i);
      if ((x[i] - anchor[i]).norm() > h / 3)
        rebuild = true;
    }
    for (const auto& t : background)
    {
      // Replace the exterior before accepting more than a fourfold compression.
      if (edges(x, t).determinant() < edges(anchor, t).determinant() / 4)
      {
        rebuild = true;
        break;
      }
    }
    if (rebuild)
      kept = generate(X.cols());
    constexpr Real pad = 1.e-12; // In radii, for samples on box faces.
    old.background.insert(old.background.end(), body.cells.begin(), body.cells.end());
    const Tree grid = boxes(old.x, old.background, pad);
    const Tree water = boxes(old.x, old.wet, pad);
    const auto clamp = [&](Vec p) -> Vec {
      p.y() = std::abs(p.y());
      return p.cwiseMax(low).cwiseMin(high);
    };
    const auto level = [&](const Vec& p) {
      const auto a = sample(grid, old.background, old.x, p);
      if (!a)
        Alert::Exception() << "Scalar sample outside " << p.transpose() << Alert::Raise;
      Real value = 0;
      for (Index j = 0; j < 4; ++j)
        value += a->weights[j] * old.phi[a->nodes[j]];
      return value;
    };
    const auto fluid = [&](const Vec& p) { return sample(water, old.wet, old.x, p); };
    // The material interior is part of the level-set background only.
    // Extend from the free surface there, even on the wet side of the skin.
    phi.resize(x.size());
    for (Index i = 0; i < x.size(); ++i)
    {
      const Vec p = x[i];
      if (const auto it = kept.find(i); it != kept.end())
      {
        phi[i] = old.phi[it->second];
        continue;
      }
      const Real a = level(p);
      Vec u = Vec::Zero();
      if (std::abs(a) < 3 * h && (i < X.cols() || a >= 0))
        u = closest(old, old.surface, free, p)(old);
      else if (a < 0)
      {
        if (auto v = fluid(p))
          u = (*v)(old);
      }
      phi[i] = u.squaredNorm() ? level(clamp(p - dt * u)) : a;
    }
    Optional<Columns> flux;
    if (conservative)
      flux.emplace(old, dt);
    cut(flux ? &*flux : nullptr);
    old.contact.insert(old.contact.end(), old.surface.begin(), old.surface.end());
    const Tree wall = boxes(old.x, old.contact);
    velocity = Field::Zero(3, x.size());
    Field lift = velocity;
    const Vec momentum = old.velocity * old.mass;
    Vec mobile = Vec::Zero();
    const auto extend = [&](const Vec& p) {
      if (auto v = fluid(p))
        return *v;
      return closest(old, old.contact, wall, p);
    };
    std::vector<Stencil> donors(x.size());
    std::vector<bool> reflect(x.size());
    Vector demand = Vector::Zero(old.mass.size());
    for (Index i = 0; i < x.size(); ++i)
    {
      if (!mass[i])
        continue;
      if (auto it = kept.find(i); it != kept.end() && old.mass[it->second])
        donors[i] = {{it->second}, {1}};
      else
      {
        const Vec q = x[i] - dt * extend(x[i])(old);
        donors[i] = extend(clamp(q));
        reflect[i] = q.y() < 0;
      }
      const auto& [nodes, weights] = donors[i];
      for (Index j = 0; j < 4; ++j)
        demand[nodes[j]] += mass[i] * weights[j];
      for (Index j = 0; j < 3; ++j)
      {
        if (x[i][j] != low[j] && x[i][j] != high[j])
          mobile[j] += mass[i];
      }
    }
    const auto transport = [&]() {
      for (Index i = 0; i < x.size(); ++i)
      {
        if (!mass[i])
          continue;
        velocity.col(i) = donors[i](old);
        if (reflect[i])
          velocity(1, i) *= -1;
        for (Index j = 0; j < 3; ++j)
        {
          if (x[i][j] == low[j] || x[i][j] == high[j])
            velocity(j, i) = 0;
        }
      }
    };
    transport();
    const Real budget = old.kinetic(old.velocity);
    raw = kinetic(velocity) - budget;
    if (flux)
    {
      remap(*this, old, *flux, kept);
      return;
    }
    // A trace on a tiny cut may supply a much larger star after a fit.
    // By convexity, its contribution is bounded by demand times speed
    // squared. Scale down donors supplying more mass than their own.
    // Then move as far as the quadratic budget allows toward the sample.
    if (raw > 0)
    {
      const Field sampled = velocity;
      for (Index i = 0; i < demand.size(); ++i)
      {
        if (demand[i] > old.mass[i])
          old.velocity.col(i) *= std::sqrt(old.mass[i] / demand[i]);
      }
      transport();
      const Field change = sampled - velocity;
      const Real a = kinetic(change),
                 b = velocity.cwiseProduct(change).colwise().sum().dot(mass);
      const Real c = std::min(Real(0), kinetic(velocity) - budget);
      if (a > 0)
      {
        const Real root = (std::sqrt(b * b - 4 * a * c) - b) / (2 * a);
        velocity += std::clamp(root, Real(0), Real(1)) * change;
      }
    }
    // Orthogonal lift in the same lumped metric as the pressure projection.
    const Vec current = velocity * mass;
    for (Index i = 0; i < x.size(); ++i)
    {
      for (Index j : {0, 2})
      {
        if (mass[i] && x[i][j] != low[j] && x[i][j] != high[j])
        {
          lift(j, i) = momentum[j] / mobile[j];
          velocity(j, i) -= current[j] / mobile[j];
        }
      }
    }
    const Real available = budget - kinetic(lift);
    if (available < -allowance)
      Alert::Exception() << "Infeasible transfer." << Alert::Raise;
    const Real k = kinetic(velocity);
    scale = k > 0 ? std::sqrt(std::clamp(available / k, Real(0), Real(1))) : 1;
    velocity = lift + scale * velocity;
    transfer = kinetic(velocity) - budget;
  }
}
