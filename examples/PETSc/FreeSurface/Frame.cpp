/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include <fstream>
#include <numeric>
#include <iomanip>
#include "Entry.h"

namespace FreeSurface
{
  void Basin::save(Index step, const Field& V, const Vector& stretch) const
  {
    // Refine a display copy along exactly the same skin edges, in the same
    // order as the water. Retain the parent P1 gradient on each child.
    const auto name = "step-" + std::to_string(step);
    std::ofstream mesh(name + ".mesh"), fields(name + ".sol");
    std::vector<Tet> solid = body.cells;
    IndexVector parent(solid.size());
    std::iota(parent.begin(), parent.end(), 0);
    Field material = Field::Zero(3, x.size());
    material.leftCols(V.cols()) = V;
    auto sorted = cuts;
    std::sort(sorted.begin(), sorted.end(), [](const auto& a, const auto& b) {
      return std::tie(a.i, a.j) < std::tie(b.i, b.j);
    });
    for (const auto& l : sorted)
    {
      material.col(l.node) = l(V);
      const Index end = solid.size();
      for (Index i = 0; i < end; ++i)
      {
        auto t = solid[i];
        const auto a = std::ranges::find(t, l.i), b = std::ranges::find(t, l.j);
        if (a == t.end() || b == t.end())
          continue;
        solid[i][a - t.begin()] = l.node;
        *b = l.node;
        solid.push_back(t);
        parent.push_back(parent[i]);
      }
    }
    mesh << "MeshVersionFormatted 2\nDimension 3\nVertices\n"
         << x.size() << '\n'
         << std::setprecision(17);
    fields << "MeshVersionFormatted 2\nDimension 3\nSolAtVertices\n"
           << x.size() << "\n2 2 2\n"
           << std::setprecision(9);
    for (Index i = 0; i < x.size(); ++i)
    {
      for (Index j = 0; j < 3; ++j)
        mesh << radius * x[i][j] << ' ';
      mesh << "0\n";
      for (Index j = 0; j < 3; ++j)
        fields << wave * velocity(j, i) << ' ';
      for (Index j = 0; j < 3; ++j)
        fields << wave * material(j, i) << ' ';
      fields << '\n';
    }
    const Index count = wet.size() + dry.size() + solid.size();
    mesh << "Tetrahedra\n" << count << '\n';
    fields << "SolAtTetrahedra\n" << count << "\n1 1\n";
    const auto write = [&](const auto& cells, Integer tag) {
      for (Index i = 0; i < cells.size(); ++i)
      {
        if (!(edges(x, cells[i]).determinant() > 0))
          Alert::Exception() << "Invalid frame determinant." << Alert::Raise;
        for (Index j : cells[i])
          mesh << j + 1 << ' ';
        mesh << tag << '\n';
        fields << (tag == 7 ? stretch[parent[i]] : 0) << '\n';
      }
    };
    write(wet, 1);
    write(dry, 2);
    write(solid, 7);
    mesh << "End" << std::endl;
    fields << "End" << std::endl;
    if (!mesh || !fields)
      Alert::Exception() << "Frame write failed." << Alert::Raise;
  }
}
