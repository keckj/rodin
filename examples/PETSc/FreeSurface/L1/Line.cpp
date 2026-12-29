/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#include "Line.h"
#include <Rodin/Assembly.h>
#include <Rodin/Geometry.h>
#include <Rodin/Variational.h>

namespace Entry
{
  Line::Line(const std::vector<Real>& points)
    : x(points),
      mass(x.size()),
      stiffness(x.size() - 1)
  {
    using namespace Geometry;
    using namespace Variational;
    auto mesh = LocalMesh::UniformGrid(Polytope::Type::Segment, {x.size()});
    for (Index i = 0; i < x.size(); ++i)
      mesh.setVertexCoordinates(i, Math::SpatialPoint{x[i]});
    P1 space(mesh);
    TrialFunction u(space);
    TestFunction v(space);
    BilinearForm m(u, v), k(u, v);
    m = Integral(u, v);
    k = Integral(Grad(u), Grad(v));
    m.assemble();
    k.assemble();
    const Math::Vector<Real> lump =
      m.getOperator() * Math::Vector<Real>::Ones(space.getSize());
    for (Index i = 0; i < x.size(); ++i)
    {
      const auto a = space.getDOFs(0, i)[0];
      mass[i] = lump[a];
      if (i + 1 < x.size())
        stiffness[i] = -k.getOperator().coeff(a, space.getDOFs(0, i + 1)[0]);
    }
  }
}
