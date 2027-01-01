/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Variational.h>
#include <iostream>

namespace
{
  using namespace Rodin;
  using namespace Geometry;
  using namespace Variational;

  /**
   * @brief Read an oriented tetrahedral mesh and return its Rodin P1 operators.
   *
   * The stream holds vertex and cell counts, vertex coordinates, then ordered
   * vertex tuples. Every scalar is a native double. Return the tetrahedron
   * volumes and gradients in input order and the assembled stiffness matrix
   * in vertex numbering. Volume is the diagonal mass for cell constants.
   */
  void assemble()
  {
    auto read = []() {
      Real x;
      if (!std::cin.read(reinterpret_cast<char*>(&x), sizeof(x)) || !std::isfinite(x))
        Alert::Exception() << "Invalid mesh data." << Alert::Raise;
      return x;
    };
    auto index = [&]() {
      const Real x = read();
      if (x < 0 || x != std::floor(x) ||
        x > std::numeric_limits<Math::SparseIndex>::max())
        Alert::Exception() << "Invalid mesh index." << Alert::Raise;
      return static_cast<Index>(x);
    };
    auto write = [](Real x) {
      std::cout.write(reinterpret_cast<const char*>(&x), sizeof(x));
    };
    const Index n = index(), count = index();
    LocalMesh::Builder builder;
    builder.initialize(3).nodes(n);
    for (Index i = 0; i < n; ++i)
    {
      const Math::SpatialPoint x{read(), read(), read()};
      builder.vertex(x);
    }
    std::vector<std::array<Index, 4>> cells(count);
    for (auto& t : cells)
    {
      for (Index& i : t)
      {
        i = index();
        if (i >= n)
          Alert::Exception() << "Vertex out of bounds." << Alert::Raise;
      }
      builder.polytope(Polytope::Type::Tetrahedron, {t[0], t[1], t[2], t[3]});
    }
    auto mesh = builder.finalize();
    if (mesh.getCellCount() != count)
      Alert::Exception() << "Inconsistent tetrahedron count." << Alert::Raise;
    P1 space(mesh);
    TrialFunction u(space);
    TestFunction v(space);
    BilinearForm k(u, v);
    k = Integral(Grad(u), Grad(v));
    k.assemble();
    IndexVector vertex(n);
    for (Index i = 0; i < n; ++i)
      vertex[space.getDOFs(0, i)[0]] = i;
    auto gradient = Grad(u);
    for (auto c = mesh.getCell(); c; ++c)
    {
      const Point point(*c, Polytope::Traits(c->getGeometry()).getCentroid());
      if (!(point.getJacobian().determinant() > 0))
        Alert::Exception() << "Inverted water element." << Alert::Raise;
      gradient.setPolytope(*c).setIntegrationPoint(point);
      const auto& ids = space.getDOFs(3, c->getIndex());
      write(c->getMeasure());
      for (Index i = 0; i < 4; ++i)
      {
        if (vertex[ids[i]] != cells[c->getIndex()][i])
          Alert::Exception() << "Unexpected cell ordering." << Alert::Raise;
        for (Index d = 0; d < 3; ++d)
          write(gradient.getBasis(i)[d]);
      }
    }
    const Math::SparseMatrix<Real>& matrix = k.getOperator();
    for (Index j = 0; j < static_cast<Index>(matrix.outerSize()); ++j)
    {
      for (Math::SparseMatrix<Real>::InnerIterator it(matrix, j); it; ++it)
      {
        write(vertex[it.row()]);
        write(vertex[it.col()]);
        write(it.value());
      }
    }
  }
}

int main()
{
  std::ios::sync_with_stdio(false);
  assemble();
}
