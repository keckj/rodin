/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include <boost/geometry.hpp>
#include <boost/geometry/geometries/box.hpp>
#include <boost/geometry/geometries/point.hpp>
#include <boost/geometry/index/rtree.hpp>
#include "Reconstruction.h"

namespace FreeSurface
{
  void Reconstruction::improve(MMG::Mesh& mesh) const
  {
    auto x = mesh.getVertices();
    const auto& incidence = mesh.getConnectivity();
    // Trial coordinates live outside the mesh. Only one vertex changes
    // per trial, so its entire star suffices to certify the signed volumes.
    const auto ratio = [&](Index j) {
      const auto& v = incidence.getIncidence({3, 0}, j);
      const auto a = x[v[0]];
      const Real det = (x[v[1]] - a).dot((x[v[2]] - a).cross(x[v[3]] - a));
      return meanRatio(x, v, det);
    };
    IndexSet mobile;
    for (Index j = 0; j < mesh.getCellCount(); ++j)
    {
      if (ratio(j) >= tetrahedronFloor)
        continue;
      for (Index i : incidence.getIncidence({3, 0}, j))
      {
        if (!mesh.getRequiredVertices().count(i))
          mobile.insert(i);
      }
    }
    if (mobile.empty())
      return;
    IndexMap<size_t> walls;
    for (auto face = mesh.getBoundary(); face; ++face)
    {
      for (Index i : face->getVertices())
        walls[i] |= size_t(1) << (*face->getAttribute() - Wall);
    }
    // Search along unconstrained axes up to the MMG Hausdorff scale.
    // Two halvings also test moves inside a narrow star.
    constexpr size_t levels = 3;
    for (Index i : mobile)
    {
      const auto minimum = [&]() {
        Real q = 1;
        for (Index j : incidence.getIncidence({0, 3}, i))
          q = std::min(q, ratio(j));
        return q;
      };
      Real best = minimum();
      if (best >= tetrahedronFloor)
        continue;
      const auto origin = x[i];
      auto point = origin;
      for (Index k = 0; k < 3; ++k)
      {
        if (walls[i] & (size_t(1) << k))
          continue;
        for (Real delta : {-hausdorff(), hausdorff()})
        {
          for (size_t l = 0; l < levels; ++l, delta /= 2)
          {
            x(k, i) = origin[k] + delta;
            const Real q = minimum();
            if (q > best)
            {
              best = q;
              point = x[i];
            }
          }
        }
        x(k, i) = origin[k];
      }
      for (Index k = 0; k < 3; ++k)
        x(k, i) = point[k];
    }
    for (Index i : mobile)
      mesh.setVertexCoordinates(i, x[i]);
  }

  bool Reconstruction::manifold(const MMG::Mesh& mesh, const IndexMap<size_t>& walls)
  {
    // At each surface vertex the opposite edges must make one circle, or
    // one interval whose endpoints lie on the box together with the vertex.
    IndexMap<IndexMap<IndexVector>> links;
    for (auto face = mesh.getFace(); face; ++face)
    {
      const auto& cells = mesh.getConnectivity().getIncidence({2, 3}, face->getIndex());
      const bool separates = cells.size() == 2 &&
        mesh.getAttribute(3, cells[0]) != mesh.getAttribute(3, cells[1]);
      if (cells.empty() || cells.size() > 2 || separates != (face->getAttribute() == Interface))
        Alert::Exception() << "Invalid face incidence." << Alert::Raise;
      if (!separates)
        continue;
      const auto& v = face->getVertices();
      for (size_t j = 0; j < 3; ++j)
      {
        const Index a = v[(j + 1) % 3], b = v[(j + 2) % 3];
        links[v[j]][a].push_back(b);
        links[v[j]][b].push_back(a);
      }
    }
    for (auto& [i, link] : links)
    {
      size_t ends = 0;
      for (const auto& [j, adjacent] : link)
      {
        const bool boundary = walls.count(i) && walls.count(j) && (walls.at(i) & walls.at(j));
        if (adjacent.size() != (boundary ? 1 : 2))
          return false;
        ends += boundary;
      }
      IndexVector stack{link.begin()->first};
      while (!stack.empty())
      {
        const auto j = stack.back();
        stack.pop_back();
        if (const auto it = link.find(j); it != link.end())
        {
          stack.insert(stack.end(), it->second.begin(), it->second.end());
          link.erase(it);
        }
      }
      if (!link.empty() || ends != (walls.count(i) ? 2 : 0))
        return false;
    }
    return true;
  }

  void Reconstruction::tetrahedralLoad(const State& old, const IndexVector& cells,
    State& next, Math::RealMatrix& rhs) const
  {
    namespace bg = boost::geometry;
    namespace bgi = bg::index;
    using Corner = bg::model::point<Real, 3, bg::cs::cartesian>;
    using Box = bg::model::box<Corner>;
    using Entry = std::pair<Box, Index>;
    const auto box = [](const MMG::Mesh& mesh, const Polytope& cell) {
      auto lo = mesh.getVertexCoordinates(cell.getVertices()[0]), hi = lo;
      for (Index i : cell.getVertices())
      {
        const auto x = mesh.getVertexCoordinates(i);
        for (Index j = 0; j < 3; ++j)
        {
          lo[j] = std::min(lo[j], x[j]);
          hi[j] = std::max(hi[j], x[j]);
        }
      }
      return Box(Corner(lo.x(), lo.y(), lo.z()), Corner(hi.x(), hi.y(), hi.z()));
    };
    std::vector<Entry> entries;
    for (Index i : cells)
      entries.emplace_back(box(old.mesh, *old.mesh.getCell(i)), i);
    // Bulk load the active source boxes. Touching boxes are candidates too.
    const bgi::rtree<Entry, bgi::quadratic<16>> tree(entries.begin(), entries.end());

    using Hats = Eigen::Vector4d;
    struct Sample
    {
      Hats hat;
      SpatialPoint u;
    };
    for (auto cell = next.mesh.getCell(); cell; ++cell)
    {
      if (required(next.mesh).count(cell->getIndex()))
        continue;
      const Real rho = flow.fluid(*cell->getAttribute()).density;
      if (!rho)
        continue;
      const Point x(*cell, Polytope::Traits(cell->getGeometry()).getVertex(0));
      const auto& inverse = x.getJacobianInverse();
      Real covered = 0;
      Eigen::Matrix<Real, 4, 3> load = Eigen::Matrix<Real, 4, 3>::Zero();
      for (auto it = tree.qbegin(bgi::intersects(box(next.mesh, *cell)));
           it != tree.qend(); ++it)
      {
        std::vector<Sample> samples;
        const auto source = old.mesh.getCell(it->second);
        for (Index i : source->getVertices())
        {
          const auto y = inverse * (old.mesh.getVertexCoordinates(i) - x.getPhysicalCoordinates());
          const auto& v = old.space.getDOFs(0, i);
          samples.push_back({{1 - y.x() - y.y() - y.z(), y.x(), y.y(), y.z()},
            {old.velocity[v[0]], old.velocity[v[1]], old.velocity[v[2]]}});
        }
        // Outward loops. Share each strict intersection between its two faces.
        std::vector<IndexVector> faces{{1, 2, 3}, {0, 3, 2}, {0, 1, 3}, {0, 2, 1}};
        for (Index k = 0; k < 4 && !faces.empty(); ++k)
        {
          // Snap roundoff in the reference plane predicate.
          constexpr Real coplanar = 64 * std::numeric_limits<Real>::epsilon();
          for (auto& sample : samples)
          {
            if (std::abs(sample.hat[k]) <= coplanar * sample.hat.lpNorm<1>())
              sample.hat[k] = 0;
          }
          bool positive = false, negative = false;
          for (const auto& face : faces)
          {
            for (Index i : face)
            {
              positive |= samples[i].hat[k] > 0;
              negative |= samples[i].hat[k] < 0;
            }
          }
          if (!positive)
            faces.clear();
          if (!positive || !negative)
            continue;
          FlatMap<std::pair<Index, Index>, Index> intersections;
          // Classify exact zeros inside and keep a distinct cut index per
          // crossing edge, even if its position equals an existing vertex.
          // Coincident edges then contribute zero to the signed volume.
          const Index firstCut = samples.size();
          IndexMap<Index> cap;
          for (auto& face : faces)
          {
            IndexVector cut;
            Index a = face.back();
            for (Index b : face)
            {
              const Real p = samples[a].hat[k], q = samples[b].hat[k];
              if ((p < 0) != (q < 0))
              {
                auto [edge, inserted] =
                  intersections.try_emplace(std::minmax(a, b), samples.size());
                if (inserted)
                {
                  const Real r = p / (p - q), s = q / (q - p);
                  const auto& u = samples[a];
                  const auto& v = samples[b];
                  samples.push_back({s * u.hat + r * v.hat, s * u.u + r * v.u});
                  samples.back().hat[k] = 0;
                }
                cut.push_back(edge->second);
              }
              if (q >= 0)
                cut.push_back(b);
              a = b;
            }
            face.swap(cut);
            if (face.size() < 3)
              continue;
            a = face.back();
            for (Index b : face)
            {
              if (a >= firstCut && b >= firstCut)
                cap[b] = a;
              a = b;
            }
          }
          std::erase_if(faces, [](const auto& face) { return face.size() < 3; });
          // Near coplanarity the cut edges can form several cycles.
          // Close each one once, keeping the opposite orientation to
          // the clipped faces even when cut vertices coincide.
          if (cap.size() < 3)
            Alert::Exception() << "Degenerate intersection cap." << Alert::Raise;
          while (!cap.empty())
          {
            auto& loop = faces.emplace_back();
            Index j = cap.begin()->first;
            do
            {
              loop.push_back(j);
              const auto edge = cap.find(j);
              if (edge == cap.end())
                Alert::Exception() << "Open intersection cap." << Alert::Raise;
              j = edge->second;
              cap.erase(edge);
            } while (j != loop.front());
          }
        }
        if (faces.empty())
          continue;
        Sample center{Hats::Zero(), SpatialPoint::Zero(3)};
        Real count = 0;
        for (const auto& face : faces)
        {
          for (Index j : face)
          {
            center.hat += samples[j].hat;
            center.u += samples[j].u;
            ++count;
          }
        }
        center.hat /= count;
        center.u /= count;
        // Cone each outward triangle to the interior mean. The determinant
        // in target coordinates is the signed fraction of the target volume.
        for (const auto& face : faces)
        {
          for (Index j = 2; j < face.size(); ++j)
          {
            const Sample* t[] = {&center, &samples[face[0]], &samples[face[j - 1]],
              &samples[face[j]]};
            Eigen::Matrix3d J;
            for (Index i = 0; i < 3; ++i)
              J.col(i) = (t[i + 1]->hat - center.hat).tail<3>();
            const Real fraction = J.determinant();
            covered += fraction;
            const Hats sum = center.hat + t[1]->hat + t[2]->hat + t[3]->hat;
            for (const auto* p : t)
            {
              for (Index i = 0; i < 3; ++i)
                load.col(i) += (fraction / 20) * p->u[i] * (sum + p->hat);
            }
          }
        }
      }
      constexpr Real tolerance = 1.e-9; // Same relative coverage check as on triangles.
      next.coverage = std::max(next.coverage, std::abs(covered - 1));
      if (!(std::abs(covered - 1) <= tolerance))
      {
        Alert::Exception() << "Tetrahedral coverage error " << covered - 1 << " near "
                           << x.x() << "," << x.y() << "," << x.z() << Alert::Raise;
      }
      for (Index i = 0; i < 4; ++i)
      {
        const auto& dofs = next.space.getDOFs(0, cell->getVertices()[i]);
        for (Index j = 0; j < 3; ++j)
          rhs(dofs[j], 1) += rho * cell->getMeasure() * load(i, j);
      }
    }
  }
}
