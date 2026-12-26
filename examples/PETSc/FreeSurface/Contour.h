/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_CONTOUR_H
#define RODIN_FREESURFACE_CONTOUR_H

#include "Reconstruction.h"

namespace FreeSurface
{
  /**
   * @param d Three values of an affine level set.
   * @returns Area fraction on the negative side.
   */
  inline Real fraction(std::array<Real, 3> d)
  {
    std::sort(d.begin(), d.end());
    const auto [a, b, c] = d;
    return c <= 0 ? (a < 0 ? 1 : 0)
      : a >= 0    ? 0
      : b >= 0    ? a * a / ((b - a) * (c - a))
                  : 1 - c * c / ((c - b) * (c - a));
  }

  /**
   * @brief Cut active triangles along the affine zero set.
   * @param old Background with material cells marked required.
   * @param phi Water-negative nodal values.
   * @param cuts Parent edges of new vertices, including sliding intersections.
   * @returns Fitted mesh with shared edge intersections.
   */
  inline MMG::Mesh split(
    const MMG::Mesh& old, const MMG::RealGridFunction& phi, Crossings& cuts)
  {
    const auto& incidence = old.getConnectivity();
    IndexMap<Index> cut;
    std::vector<SpatialPoint> points;
    for (auto face = old.getFace(); face; ++face)
    {
      const auto& edge = face->getVertices();
      const auto i = edge[0], j = edge[1];
      if (phi[i] * phi[j] >= 0)
        continue;
      // Interior material edges never have fluid intersections.
      const auto& star = incidence.getIncidence({1, 2}, face->getIndex());
      const auto material = [&](Index k) { return old.getRequiredTriangles().count(k); };
      if (std::all_of(star.begin(), star.end(), material))
        continue;
      cut[face->getIndex()] = old.getVertexCount() + points.size();
      const Real r = phi[i] / (phi[i] - phi[j]);
      const auto x = old.getVertexCoordinates(i);
      cuts.emplace(
        cut.at(face->getIndex()), Intersection{i, j, r, face->getAttribute() == Skin});
      points.push_back(x + r * (old.getVertexCoordinates(j) - x));
    }
    auto builder = Mesh<Context::Local>::Build();
    builder.initialize(2)
      .nodes(old.getVertexCount() + points.size())
      .reserve(2, old.getCellCount() + 2 * points.size());
    for (Index i = 0; i < old.getVertexCount(); ++i)
      builder.vertex(old.getVertexCoordinates(i));
    for (const auto& p : points)
      builder.vertex(p);
    Index count = 0;
    auto add = [&](Index i, Index j, Index k, Attribute a) {
      builder.polytope(Polytope::Type::Triangle, {i, j, k}).attribute({2, count++}, a);
    };
    for (auto cell = old.getCell(); cell; ++cell)
    {
      const auto& v = cell->getVertices();
      if (old.getRequiredTriangles().count(cell->getIndex()) ||
        (phi[v[0]] == 0 && phi[v[1]] == 0 && phi[v[2]] == 0))
      {
        add(v[0], v[1], v[2], *cell->getAttribute());
        continue;
      }
      for (auto material : {Water, Air})
      {
        IndexVector polygon;
        Index i = v[2];
        for (Index j : v)
        {
          if (phi[i] * phi[j] < 0)
            polygon.push_back(cut.at(*incidence.getIndex(1, {i, j})));
          if (material == Water ? phi[j] <= 0 : phi[j] >= 0)
            polygon.push_back(j);
          i = j;
        }
        for (Index j = 2; j < polygon.size(); ++j)
          add(polygon[0], polygon[j - 1], polygon[j], material);
      }
    }
    return builder.finalize();
  }
}

#endif
