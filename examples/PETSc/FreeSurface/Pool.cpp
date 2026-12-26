/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#include <Rodin/Geometry/Euclidean/LineSegment.h>
#include <Rodin/Geometry/Euclidean/Point.h>
#include <bit>
#include "Pool.h"

namespace FreeSurface
{
  Pool::Pool(MMG::Mesh&& base, Real h, Real film, Real level, bool floating, bool ambient,
    bool track)
    : height(level),
      area(0),
      wet(0),
      depth(0),
      minGap(0),
      correction(0),
      adaptations(0),
      m_mesh(std::move(base)),
      m_h(h),
      m_film(film),
      m_extent(0),
      m_phi(m_mesh.getVertexCount()),
      m_ambient(ambient),
      m_track(track)
  {
    protect();
    for (auto v = m_mesh.getVertex(); v; ++v)
    {
      for (Index a = 0; a < 2; ++a)
      {
        m_lower[a] = std::min(m_lower[a], v->getCoordinates()[a]);
        m_upper[a] = std::max(m_upper[a], v->getCoordinates()[a]);
      }
    }
    m_extent = std::max(m_upper.x(), m_upper.y());
    if (floating)
    {
      // Archimedes including buoyancy in the light phase.
      const Real target = (937 - 1.2) / (1000 - 1.2) * m_mesh.getArea(Solid);
      Real lo = -m_extent, hi = m_extent;
      for (size_t j = 0; j < std::numeric_limits<Real>::digits; ++j)
      {
        height = (lo + hi) / 2;
        Real submerged = 0;
        for (auto c = m_mesh.getCell(); c; ++c)
        {
          if (c->getAttribute() != Solid)
            continue;
          const auto& v = c->getVertices();
          const auto d = [&](Index i) {
            return m_mesh.getVertexCoordinates(i).y() - height;
          };
          submerged += c->getMeasure() * fraction({d(v[0]), d(v[1]), d(v[2])});
        }
        (submerged < target ? lo : hi) = height;
      }
    }
    for (Index i = 0; i < m_phi.size(); ++i)
      m_phi[i] = m_mesh.getVertexCoordinates(i).y() - height;
    adapt(!m_track);
  }

  void Pool::protect()
  {
    Reconstruction::prepare(m_mesh);
    m_mesh.trace({{{Air, Solid}, Skin}, {{Water, Solid}, Skin}});
    for (auto e = m_mesh.getFace(); e; ++e)
    {
      if (e->getAttribute() != Skin)
        continue;
      for (Index i : e->getVertices())
        m_skin.insert(i);
    }
    for (auto e = m_mesh.getBoundary(); e; ++e)
    {
      m_mesh.setRequiredEdge(e->getIndex());
      for (Index i : e->getVertices())
        m_mesh.setRequiredVertex(i);
    }
  }

  void Pool::adapt(bool splitOnly)
  {
    // Fit the interface in the exterior mesh itself. End this auxiliary cut
    // at protected vertices. The contact solve below uses the original
    // field and can still cut the interior of a whole material chord.
    P1 space(m_mesh);
    MMG::RealGridFunction phi(space);
    for (Index i = 0; i < m_phi.size(); ++i)
    {
      phi[i] = m_mesh.getRequiredVertices().count(i) || std::abs(m_phi[i]) < m_h / 100
        ? 0
        : m_phi[i];
    }
    Crossings auxiliary;
    auto mesh = split(m_mesh, phi, auxiliary);
    if (splitOnly)
    {
      // Retain a supplied grading. Only the new free vertices have been added.
      m_phi.resize(mesh.getVertexCount(), 0);
      m_mesh = std::move(mesh);
      protect();
      return;
    }
    Reconstruction::prepare(mesh);
    mesh.trace({{{Air, Solid}, Skin}, {{Water, Solid}, Skin}});
    for (auto e = mesh.getBoundary(); e; ++e)
    {
      mesh.setRequiredEdge(e->getIndex());
      for (Index i : e->getVertices())
        mesh.setRequiredVertex(i);
    }
    P1 Q(mesh);
    MMG::RealGridFunction size(Q);
    // Grow away from the contact region but resolve the skin and its wake.
    Real x = 0, y = 0;
    for (Index i : m_skin)
    {
      x += mesh.getVertexCoordinates(i).x() / m_skin.size();
      y += mesh.getVertexCoordinates(i).y() / m_skin.size();
    }
    const Real radius = m_h * m_skin.size() / 8;
    for (Index i = 0; i < mesh.getVertexCount(); ++i)
    {
      const auto p = mesh.getVertexCoordinates(i);
      const Real distance = std::max(0., std::hypot(p.x() - x, p.y() - y) - radius);
      size[i] = m_h + distance / 3;
      if (m_track)
      {
        // Keep a one-spacing collar at twice the nominal resolution.
        // Continue with the exterior grading even at stretched tips.
        Real d = std::numeric_limits<Real>::max();
        for (Index j : m_skin)
          d = std::min(d, (p - mesh.getVertexCoordinates(j)).norm());
        size[i] = std::min(size[i], m_h / 2 + std::max(0., d - m_h) / 3);
        // Continue the refinement along the surface left behind the disk.
        const Real outside = std::max({0., -radius - p.x(), p.x() - x - radius});
        const Real level = i < m_phi.size() ? m_phi[i] : 0;
        size[i] = std::min(size[i], m_h + std::hypot(outside, level) / 3);
      }
    }
    MMG::Adapt()
      .setHMin(m_h / 3)
      .setHMax(m_extent / 2)
      .setHausdorff(m_h / 40)
      .setAngleDetection(false)
      .adapt(mesh, size);
    mesh = Reconstruction::rebuild(mesh);
    Reconstruction::prepare(mesh);
    const auto image = Reconstruction::pin(m_mesh, mesh);
    // Restore the original order of every solid cell and vertex.
    Mesh<Context::Local>::Builder builder;
    builder.initialize(2).nodes(mesh.getVertexCount());
    IndexMap<Index> order;
    Index count = 0;
    for (auto c = m_mesh.getCell(); c; ++c)
    {
      if (c->getAttribute() != Solid)
        continue;
      for (Index i : c->getVertices())
        order[image.at(i)] = i;
    }
    for (Index i = 0; i < order.size(); ++i)
      builder.vertex(m_mesh.getVertexCoordinates(i));
    std::vector<Real> next(m_phi.begin(), m_phi.begin() + order.size());
    Location::AABB sampler(m_mesh);
    for (Index i = 0; i < m_phi.size(); ++i)
      phi[i] = m_phi[i];
    for (Index i = 0; i < mesh.getVertexCount(); ++i)
    {
      if (order.count(i))
        continue;
      const auto p = mesh.getVertexCoordinates(i);
      const auto sample = sampler.locate(p);
      if (!sample)
        Alert::Exception() << "Exterior point outside old mesh." << Alert::Raise;
      order.emplace(i, next.size());
      builder.vertex(p);
      const Real value = phi(*sample);
      const bool fitted = Flow::supports(mesh, i, Water) && Flow::supports(mesh, i, Air);
      next.push_back(fitted && std::abs(value) < m_h / 8 ? 0 : value);
    }
    for (auto c = m_mesh.getCell(); c; ++c)
    {
      if (c->getAttribute() == Solid)
      {
        const auto& v = c->getVertices();
        builder.polytope(c->getGeometry(), {v[0], v[1], v[2]})
          .attribute({2, count++}, Solid);
      }
    }
    for (auto c = mesh.getCell(); c; ++c)
    {
      if (c->getAttribute() != Solid)
      {
        const auto& v = c->getVertices();
        builder
          .polytope(c->getGeometry(), {order.at(v[0]), order.at(v[1]), order.at(v[2])})
          .attribute({2, count++}, Air);
      }
    }
    m_mesh = builder.finalize();
    m_phi.swap(next);
    protect();
    ++adaptations;
  }

  std::unique_ptr<DiskState> Pool::fit(const DiskState* old, Real dt, bool force)
  {
    constexpr Real repair = 0.22; // Scaled Jacobian for background fluid cells.
    // Continue the water velocity by closest point on the fitted free surface.
    // Use the same trace for scalar advection and newly wet vertices.
    std::vector<Index> surface;
    if (old)
    {
      for (auto e = old->mesh.getFace(); e; ++e)
      {
        if (e->getAttribute() == Interface)
          surface.push_back(e->getIndex());
      }
    }
    const auto extend = [&](const SpatialPoint& x) {
      using XY = Euclidean::Point2D<Real>;
      const XY target(x.x(), x.y());
      Real best = std::numeric_limits<Real>::max();
      SpatialPoint value{0, 0};
      for (Index j : surface)
      {
        auto e = old->mesh.getFace(j);
        const auto& v = e->getVertices();
        const auto a = old->mesh.getVertexCoordinates(v[0]);
        const auto b = old->mesh.getVertexCoordinates(v[1]);
        const Euclidean::LineSegment2D<Real> line(XY(a.x(), a.y()), XY(b.x(), b.y()));
        const auto q = line.project(target);
        const Real distance = (target - q).squaredNorm();
        if (distance < best)
        {
          best = distance;
          const Real r = (q - line.start()).norm() / line.length();
          value = old->velocity(Point(*e, SpatialPoint{r}));
        }
      }
      return value;
    };

    if (old)
    {
      P1 Q(m_mesh);
      MMG::RealGridFunction phi(Q);
      for (Index i = 0; i < m_phi.size(); ++i)
        phi[i] = m_phi[i];
      Location::AABB locator(m_mesh);
      // In the ambient model use a three-cell band in the advected scalar.
      // Elsewhere keep the one-layer exterior average on the skin.
      for (Index i = 0; i < m_phi.size(); ++i)
      {
        if (phi[i] == 0 && !m_mesh.getRequiredVertices().count(i) &&
          std::ranges::none_of(m_skin, [&](Index j) {
            return (m_mesh.getVertexCoordinates(i) - m_mesh.getVertexCoordinates(j)).norm() <
              3 * m_h;
          }))
          continue;
        SpatialPoint u{0, 0};
        if (m_ambient && std::abs(phi[i]) < 3 * m_h &&
          (m_skin.count(i) ||
            (!m_mesh.getRequiredVertices().count(i) && !Flow::supports(old->mesh, i, Water))))
          u = extend(old->mesh.getVertexCoordinates(i));
        else if (m_skin.count(i))
        {
          Real weight = 0;
          for (Index j : m_mesh.getConnectivity().getIncidence({0, 2}, i))
          {
            for (Index k : m_mesh.getCell(j)->getVertices())
            {
              if (m_mesh.getRequiredVertices().count(k))
                continue;
              const auto& dofs = old->space.getDOFs(0, k);
              const Real w = 1 /
                (m_mesh.getVertexCoordinates(k) - m_mesh.getVertexCoordinates(i)).norm();
              for (Index a = 0; a < 2; ++a)
                u[a] += w * old->velocity[dofs[a]];
              weight += w;
            }
          }
          if (weight)
            u /= weight;
        }
        else
        {
          const auto& dofs = old->space.getDOFs(0, i);
          for (Index a = 0; a < 2; ++a)
            u[a] = old->velocity[dofs[a]];
        }
        auto p = old->mesh.getVertexCoordinates(i) - dt * u;
        for (Index a = 0; a < 2; ++a)
          p[a] = std::clamp(p[a], m_lower[a], m_upper[a]);
        const auto sample = locator.locate(p);
        if (!sample)
        {
          Alert::Exception() << "Lost characteristic at " << p.transpose()
                             << Alert::Raise;
        }
        m_phi[i] = phi(*sample);
      }
      for (Index i = 0; i < m_phi.size(); ++i)
        m_mesh.setVertexCoordinates(i, old->mesh.getVertexCoordinates(i));
      for (auto c = m_mesh.getCell(); c; ++c)
      {
        if (c->getAttribute() == Solid)
          continue;
        const Point x(*c, Polytope::Traits(c->getGeometry()).getCentroid());
        const auto& J = x.getJacobian();
        if (!(J.determinant() > 0))
          Alert::Exception() << "Inverted background cell." << Alert::Raise;
        force |= 2 * J.determinant() < repair * J.squaredNorm();
      }
      if (force)
        adapt();
    }

    P1 Q(m_mesh);
    MMG::RealGridFunction phi(Q);
    for (Index i = 0; i < m_phi.size(); ++i)
      phi[i] = m_phi[i];
    // Convert the prescribed physical length to a level increment using
    // the mean exterior slope. Advection need not preserve unit gradient.
    const auto gradient = Grad(phi);
    IndexMap<Real> slope;
    for (Index i : m_skin)
    {
      Real sum = 0;
      size_t count = 0;
      for (Index j : m_mesh.getConnectivity().getIncidence({0, 2}, i))
      {
        const auto c = m_mesh.getCell(j);
        if (c->getAttribute() == Solid)
          continue;
        const Point center(*c, Polytope::Traits(c->getGeometry()).getCentroid());
        sum += gradient(center).norm();
        ++count;
      }
      slope[i] = sum / count;
    }
    for (const auto& [i, g] : slope)
      phi[i] -= m_film * g;
    // Snap near-zero nodes before fitting the contact line.
    const Real snap = m_film == 0 ? 0 : m_h / 100;
    for (Index i = 0; i < m_phi.size(); ++i)
    {
      if (std::abs(phi[i]) < snap)
        phi[i] = 0;
    }
    correction = 0;
    cuts.clear();
    auto mesh = split(m_mesh, phi, cuts);
    auto& conn = mesh.getConnectivity();
    conn.compute(1, 2);
    conn.compute(2, 1);
    conn.compute(0, 2);
    mesh.trace({{{Water, Air}, Interface}, {{Water, Solid}, Skin}, {{Air, Solid}, Skin}});
    wet = 0;
    depth = 0;
    minGap = m_extent;
    for (auto e = mesh.getFace(); e; ++e)
    {
      const auto& v = e->getVertices();
      const auto& star = conn.getIncidence({1, 2}, e->getIndex());
      const auto tag = mesh.getAttribute(2, star[0]);
      const auto a = mesh.getVertexCoordinates(v[0]), b = mesh.getVertexCoordinates(v[1]);
      if (star.size() == 1)
      {
        if (tag == Solid)
          mesh.setAttribute(e.key(), Skin);
        else if ((cuts.count(v[0]) && cuts.at(v[0]).skin) ||
          (cuts.count(v[1]) && cuts.at(v[1]).skin))
          mesh.setAttribute(e.key(), Contact);
        else if (a.y() + b.y() > m_extent &&
          std::abs(a.x() - b.x()) > std::abs(a.y() - b.y()))
          mesh.setAttribute(e.key(), Outlet);
        else
        {
          mesh.setAttribute(
            e.key(), Wall + (std::abs(a.x() - b.x()) > std::abs(a.y() - b.y())));
        }
      }
      if ((e->getAttribute() == Skin || e->getAttribute() == Contact) &&
        (tag == Water || (star.size() == 2 && mesh.getAttribute(2, star[1]) == Water)))
        wet += e->getMeasure();
    }
    if (old)
    {
      // Move only fitted vertices. Pin both endpoints of every cut so that
      // the correction preserves the subdivision of its parent triangle.
      for (Index i : m_mesh.getRequiredVertices())
        mesh.setRequiredVertex(i);
      for (const auto& [k, edge] : cuts)
      {
        mesh.setRequiredVertex(k);
        mesh.setRequiredVertex(edge.i);
        mesh.setRequiredVertex(edge.j);
      }
      if (!restore(mesh, area))
      {
        // A short edge can exhaust the strain-limited steps. Distribute
        // the remainder over fitted vertices away from poor triangles.
        for (auto c = mesh.getCell(); c; ++c)
        {
          const Point x(*c, Polytope::Traits(c->getGeometry()).getCentroid());
          const auto& J = x.getJacobian();
          if (2 * J.determinant() < repair * J.squaredNorm())
          {
            for (Index i : c->getVertices())
              mesh.setRequiredVertex(i);
          }
        }
        if (!restore(mesh, area))
          Alert::Exception() << "Unresolved fitted area." << Alert::Raise;
      }
      mesh.getRequiredVertices().clear();
      for (Index i = 0; i < m_phi.size(); ++i)
      {
        const auto x = mesh.getVertexCoordinates(i);
        correction = std::max(correction, (x - m_mesh.getVertexCoordinates(i)).norm());
        m_mesh.setVertexCoordinates(i, x);
      }
    }
    for (auto e = mesh.getFace(); e; ++e)
    {
      if (e->getAttribute() != Interface)
        continue;
      for (Index i : e->getVertices())
        depth = std::max(depth, height - mesh.getVertexCoordinates(i).y());
    }
    for (const auto& [i, g] : slope)
    {
      if (g > 0)
        minGap = std::min(minGap, m_phi[i] / g);
    }
    if (!old)
      area = mesh.getArea(Water);
    else if (std::abs(mesh.getArea(Water) - area) > 1.e-11)
      Alert::Exception() << "Unresolved volume correction." << Alert::Raise;

    auto state = std::make_unique<DiskState>(std::move(mesh));
    if (!old)
      return state;
    Location::AABB sampler(old->mesh);
    for (Index i = 0; i < state->mesh.getVertexCount(); ++i)
    {
      const auto x = state->mesh.getVertexCoordinates(i);
      const bool same = i < old->mesh.getVertexCount() &&
        (old->mesh.getVertexCoordinates(i) - x).norm() == 0;
      const bool water = Flow::supports(state->mesh, i, Water);
      if (same && (!water || Flow::supports(old->mesh, i, Water)))
      {
        for (Index a = 0; a < 2; ++a)
        {
          state->velocity[state->space.getDOFs(0, i)[a]] =
            old->velocity[old->space.getDOFs(0, i)[a]];
        }
        continue;
      }
      const auto p = sampler.locate(x);
      if (!p)
        Alert::Exception() << "Lost velocity sample." << Alert::Raise;
      auto value = old->velocity(*p);
      // A newly wet node takes the closest water trace, even when the
      // squeezed gas and liquid have very different velocities.
      if (water && p->getPolytope().getAttribute() != Water)
        value = extend(x);
      for (Index a = 0; a < 2; ++a)
        state->velocity[state->space.getDOFs(0, i)[a]] = value[a];
    }
    for (auto c = state->mesh.getCell(); c; ++c)
    {
      if (c->getAttribute() != Solid)
        continue;
      for (Index i : c->getVertices())
      {
        if (!m_skin.count(i))
          state->mesh.setRequiredVertex(i);
      }
      const Index k = c->getIndex();
      if (!std::equal(c->getVertices().begin(), c->getVertices().end(),
            old->mesh.getCell(k)->getVertices().begin()))
        Alert::Exception() << "Material connectivity changed." << Alert::Raise;
      const auto equalBits = [](Real a, Real b) {
        return std::bit_cast<uint64_t>(a) == std::bit_cast<uint64_t>(b);
      };
      for (Index i : c->getVertices())
      {
        for (Index a = 0; a < 2; ++a)
        {
          if (!equalBits(state->mesh.getVertexCoordinates(i)[a],
                old->mesh.getVertexCoordinates(i)[a]))
            Alert::Exception() << "Material vertex changed." << Alert::Raise;
        }
      }
      const auto copy = [&](const auto& source, auto& target) {
        const auto& from = source.getFiniteElementSpace().getDOFs(2, k);
        const auto& to = target.getFiniteElementSpace().getDOFs(2, k);
        for (Index i = 0; i < from.size(); ++i)
        {
          target[to[i]] = source[from[i]];
          if (!equalBits(target[to[i]], source[from[i]]))
            Alert::Exception() << "Material coefficient changed." << Alert::Raise;
        }
      };
      copy(old->reference, state->reference);
      copy(old->position, state->position);
      copy(old->material, state->material);
    }
    return state;
  }
}
