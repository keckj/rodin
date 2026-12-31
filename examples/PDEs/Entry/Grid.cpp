/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#include <Rodin/Geometry.h>
#include <Rodin/Assembly.h>
#include <Rodin/Variational.h>
#include "Grid.h"

namespace Entry
{
  using namespace Geometry;
  using namespace Variational;

  Grid::Grid(int n, Real h, Real outer, bool cylinder, Real growth)
    : equator(n), stride((cylinder && std::getenv("ENTRY_TALL") ? 3 : 2) * n + 1), angle(pi / (2 * n))
  {
    std::vector<Real> radius = { 1 };
    while (radius.back() + 1.5 * h < outer)
    {
      radius.push_back(radius.back() + h);
      h *= 1 + growth;
    }
    radius.push_back(outer);
    layers = radius.size();
    count = layers * stride;
    nodes.resize(count);
    // Stiffness contributions for the right-angle vertex of each triangle.
    Mesh mesh = Mesh().UniformGrid(Polytope::Type::Triangle,
                                    { size_t(stride), size_t(layers) });
    P1 space(mesh);
    IndexVector dof(count);
    for (auto v = mesh.getVertex(); v; ++v)
    {
      const auto x = v->getCoordinates();
      dof.at(std::lround(x[0]) + stride * std::lround(x[1])) =
        space.getDOFs(0, v->getIndex())[0];
    }
    MatrixFunction metric(2, 2, [&](const Point& x) {
      const auto& c = x.getPolytope();
      Point centre(c, Polytope::Traits(c.getGeometry()).getCentroid());
      const int i = std::lround(centre.x()), j = std::lround(centre.y());
      const int k = int(centre.x()), l = int(centre.y());
      const Real s = radius[j], mid = (radius[l] + radius[l + 1]) / 2;
      const Real ds = radius[l + 1] - radius[l], t = (k + 0.5) * angle;
      Math::SpatialMatrix<Real> a(2, 2);
      a(0, 1) = a(1, 0) = 0;
      if (cylinder && k >= n)
      {
        a(0, 0) = 2 * pi * std::abs(s * s - mid * mid) / angle;
        a(1, 1) = 2 * pi * mid * angle / ds;
      }
      else
      {
        a(0, 0) = 2 * pi * std::sin(t) * ds / angle;
        a(1, 1) = 4 * pi * mid * mid * std::abs(std::cos(i * angle) - std::cos(t)) / ds;
      }
      return a;
    });
    TrialFunction p(space);
    TestFunction q(space);
    BilinearForm laplace(p, q);
    laplace = Integral(metric * Grad(p), Grad(q));
    laplace.assemble();
    const auto& stiffness = laplace.getOperator();
    for (int j = 0; j < layers; ++j)
    {
      const Real s = radius[j], lo = (s + radius[std::max(0, j - 1)]) / 2;
      const Real hi = (s + radius[std::min(j + 1, layers - 1)]) / 2;
      for (int i = 0; i < stride; ++i)
      {
        const int a = i + j * stride;
        auto& v = nodes[a];
        const Real t = i * angle, lower = std::max(0., t - angle / 2);
        const Real upper = std::min((stride - 1) * angle, t + angle / 2);
        const Real end = cylinder ? std::min(pi / 2, upper) : upper;
        const Real start = std::min(end, lower);
        const Real side = upper - std::max(end, lower);
        const Real arc = std::cos(start) - std::cos(end);
        const Real dz = (std::pow(std::sin(end), 2) - std::pow(std::sin(start), 2)) / 2;
        const Real dr = (end - start) / 2 - (std::sin(2 * end) - std::sin(2 * start)) / 4;
        v.y = cylinder && i > n ? pi / 2 - t : s * std::cos(t);
        v.volume = 2 * pi * ((hi * hi * hi - lo * lo * lo) * arc / 3 +
                             (hi * hi - lo * lo) * side / 2);
        if (!j)
        {
          v.wall = 2 * pi * dz;
          v.normal = 2 * pi * (arc + side);
        }
        // Exact intersection of the shell sector with y>=1 at tangency.
        const Real u = std::cos(start), w = std::cos(end);
        if (u > 1 / hi && end > start)
        {
          const Real left = std::max(lo, 1 / u);
          const Real right = w > 1 / hi ? std::max(left, 1 / w) : hi;
          v.wet = 2 * pi * ((u * (right * right * right - left * left * left) +
                            arc * (hi * hi * hi - right * right * right)) / 3 -
                           (right * right - left * left) / 2);
          v.wet = std::clamp(v.wet, 0., v.volume);
        }
        if (i + 1 < stride)
        {
          const bool straight = cylinder && i >= n;
          const Real area = straight ? pi * (hi * hi - lo * lo)
                                     : pi * (hi * hi - lo * lo) * std::sin(upper);
          const Pair2 normal = straight ? Pair2(0, -1) :
                                          Pair2(std::cos(upper), -std::sin(upper));
          faces.push_back({ a, a + 1, area * normal, straight ? angle : s * angle,
                            -stiffness.coeff(dof[a], dof[a + 1]) });
        }
        if (j + 1 < layers)
        {
          const Pair2 area = 2 * pi * hi * Pair2(hi * dr + side, hi * dz);
          faces.push_back({ a, a + stride, area, radius[j + 1] - s,
                            -stiffness.coeff(dof[a], dof[a + stride]) });
        }
      }
    }
    for (const auto& face : faces)
    {
      if (!(face.stiffness > 0))
        Alert::Exception() << "Nonpositive element conductance." << Alert::Raise;
    }
  }
}
