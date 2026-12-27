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
  void Basin::save(Index step, const Body& body, const Field& X) const
  {
    // MEDIT, in metres. The fluid and solid share no vertex indices.
    std::ofstream out("step-" + std::to_string(step) + ".mesh");
    out << "MeshVersionFormatted 2\nDimension 3\nVertices\n"
        << x.size() + X.cols() << '\n'
        << std::setprecision(17);
    for (const Vec& p : x)
      out << radius * p.transpose() << " 1\n";
    for (Index i = 0; i < X.cols(); ++i)
      out << radius * X.col(i).transpose() << " 7\n";
    out << "Triangles\n" << surface.size() + body.skin.size() << '\n';
    const auto write = [&](const auto& cells, Index offset, Index tag) {
      for (const auto& t : cells)
      {
        for (Index i : t)
          out << i + offset + 1 << ' ';
        out << tag << '\n';
      }
    };
    write(surface, 0, 3);
    write(body.skin, x.size(), 7);
    out << "Tetrahedra\n" << wet.size() + body.cells.size() << '\n';
    write(wet, 0, 1);
    write(body.cells, x.size(), 7);
    out << "End" << std::endl;
    if (!out)
      Alert::Exception() << "Mesh output failed." << Alert::Raise;
  }
}
