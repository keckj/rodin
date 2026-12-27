/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "Entry.h"
#include "Reconstruction.h"

#include "WaterAudit.h"

namespace FreeSurface
{
  void Basin::remesh(const IndexVector& bad, Index rings)
  {
    using namespace Geometry;
    const Real budget = kinetic(velocity), spin = angular(), total = mass.sum();
    const Vec target = velocity * mass, first = moment();
    auto build = Mesh<Context::Local>::Build();
    build.initialize(3).nodes(x.size()).reserve(3, wet.size());
    for (const Vec& p : x)
      build.vertex(SpatialPoint{p.x(), p.y(), p.z()});
    for (Index i = 0; i < wet.size(); ++i)
    {
      const auto& t = wet[i];
      build.polytope(Polytope::Type::Tetrahedron, {t[0], t[1], t[2], t[3]})
        .attribute({3, i}, Water);
    }
    MMG::Mesh mesh = build.finalize();
    mesh.getConnectivity().compute(2, 3).compute(0, 3);
    State old(std::move(mesh));
    for (Index i = 0; i < x.size(); ++i)
    {
      for (Index j = 0; j < 3; ++j)
        old.velocity[old.space.getDOFs(0, i)[j]] = velocity(j, i);
    }
    auto patch = old.mesh;
    IndexSet active;
    for (Index k : bad)
    {
      for (Index i : wet[k])
        active.insert(i);
    }
    // Expand the free interior patch on an infeasible transfer.
    for (Index j = 0; j < rings; ++j)
    {
      IndexSet extra;
      for (Index i : active)
      {
        for (Index k : patch.getConnectivity().getIncidence({0, 3}, i))
        {
          for (Index v : wet[k])
            extra.insert(v);
        }
      }
      active.insert(extra.begin(), extra.end());
    }
    for (Index k = 0; k < wet.size(); ++k)
    {
      if (std::ranges::none_of(wet[k], [&](Index i) { return active.count(i); }))
        Reconstruction::pinCell(patch, k);
    }
    // Pin every exterior facet, including planar walls.
    for (auto f = patch.getBoundary(); f; ++f)
    {
      patch.setAttribute(f.key(), Skin);
      patch.setRequiredTriangle(f->getIndex());
      for (Index i : f->getVertices())
        patch.setRequiredVertex(i);
    }
    auto adapted = patch;
    MMG::Optimizer().setAngleDetection(false).optimize(adapted);
    auto result = Reconstruction::rebuild(adapted);
    result.getConnectivity().compute(2, 3).compute(0, 3);
    for (auto f = result.getBoundary(); f; ++f)
      result.setAttribute(f.key(), Skin);
    State next(std::move(result));
    const auto image = Reconstruction::pin(patch, next.mesh);
    for (auto [i, j] : image)
    {
      for (Index k = 0; k < 3; ++k)
        next.velocity[next.space.getDOFs(0, j)[k]] = velocity(k, i);
    }
    const FreeSurface::Flow flow{{rho, viscosity}, {0, 0}, g, 0, false};
    const Reconstruction fit{flow, h, h};
    if (!fit.project(old, patch, next, fit.measure(old)))
    {
      constexpr Index maximum = 8; // Bound the expansion to three local attempts.
      if (rings < maximum)
        return remesh(bad, rings + 3);
      Alert::Exception() << "Overlap projection infeasible." << Alert::Raise;
    }
    Optional<State> reverse;
    if (audit && audit->reverse())
    {
      reverse.emplace(std::move(patch));
      for (auto [i, j] : image)
      {
        for (Index k = 0; k < 3; ++k)
        {
          reverse->velocity[reverse->space.getDOFs(0, i)[k]] =
            next.velocity[next.space.getDOFs(0, j)[k]];
        }
      }
      if (!fit.project(next, next.mesh, *reverse, fit.measure(next)))
        Alert::Exception() << "Infeasible reverse projection." << Alert::Raise;
      coverage = std::max(coverage, reverse->coverage);
    }
    coverage = std::max(coverage, next.coverage);
    for (auto& f : surface)
    {
      for (Index& i : f)
        i = image.at(i);
    }
    x.resize(next.mesh.getVertexCount());
    velocity.resize(3, x.size());
    for (Index i = 0; i < x.size(); ++i)
    {
      for (Index k = 0; k < 3; ++k)
      {
        x[i][k] = next.mesh.getVertexCoordinates(i)[k];
        velocity(k, i) = next.velocity[next.space.getDOFs(0, i)[k]];
      }
    }
    wet.clear();
    for (auto c = next.mesh.getCell(); c; ++c)
    {
      const auto& v = c->getVertices();
      wet.push_back({v[0], v[1], v[2], v[3]});
    }
    measure();
    constexpr Real drift =
      1.e-9; // Accumulation allowance for scaled mass and moments on the pinned patch.
    if (std::abs(mass.sum() - total) > drift || (moment() - first).norm() > drift)
      Alert::Exception() << "Remesh changed the domain." << Alert::Raise;
    if (audit)
      audit->record(*this, "forward");
    if (reverse)
    {
      IndexVector back(x.size());
      for (auto [i, j] : image)
        back[j] = i;
      for (auto& f : surface)
      {
        for (Index& i : f)
          i = back.at(i);
      }
      x.resize(reverse->mesh.getVertexCount());
      velocity.resize(3, x.size());
      for (Index i = 0; i < x.size(); ++i)
      {
        for (Index k = 0; k < 3; ++k)
        {
          x[i][k] = reverse->mesh.getVertexCoordinates(i)[k];
          velocity(k, i) = reverse->velocity[reverse->space.getDOFs(0, i)[k]];
        }
      }
      wet.clear();
      for (auto c = reverse->mesh.getCell(); c; ++c)
      {
        const auto& v = c->getVertices();
        wet.push_back({v[0], v[1], v[2], v[3]});
      }
      measure();
      audit->record(*this, "reverse");
    }
    balance(target, spin, budget);
    ++fits;
  }
}
