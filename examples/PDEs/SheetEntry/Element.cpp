/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#include <iomanip>
#include <Rodin/Geometry.h>
#include <Rodin/Assembly.h>
#include <Rodin/Variational.h>

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

// Quadratic interpolation functions ordered by vertices then edges 01, 12, 20.
static Real shape(int k, const Point& x)
{
  const Real l[] = {1 - x.x() - x.y(), x.x(), x.y()};
  if (k < 3)
    return l[k] * (2 * l[k] - 1);
  return 4 * l[k - 3] * l[(k - 2) % 3];
}

int main()
{
  Mesh<Context::Local>::Builder builder;
  builder.initialize(2).nodes(3);
  builder.vertex(Math::SpatialPoint{0., 0.});
  builder.vertex(Math::SpatialPoint{1., 0.});
  builder.vertex(Math::SpatialPoint{0., 1.});
  Index triangle;
  builder.polytope(Polytope::Type::Triangle, {0, 1, 2}, triangle);
  Mesh mesh = builder.finalize();
  mesh.getConnectivity().compute(1, 2);
  mesh.getConnectivity().compute(2, 1);
  H1 space(std::integral_constant<size_t, 2>{}, mesh);
  TrialFunction phi(space);
  TestFunction v(space);
  GridFunction basis(space);
  // Apply the actual functionals to each polynomial, irrespective of ordering.
  Eigen::Matrix<Real, 6, 6> transform;
  for (int k = 0; k < 6; ++k)
  {
    RealFunction polynomial = [k](const Point& x) { return shape(k, x); };
    basis = polynomial;
    transform.col(k) = basis.getData();
  }
  std::cout << std::setprecision(17);
  // The mapped r |J| J^-1 J^-T has three independent entries at each node.
  for (int k = 0; k < 6; ++k)
  {
    for (int component = 0; component < 3; ++component)
    {
      MatrixFunction metric(2, 2, [=](const Point& x) {
        Math::SpatialMatrix<Real> a(2, 2);
        for (int i = 0; i < 2; ++i)
        {
          for (int j = 0; j < 2; ++j)
            a(i, j) = i + j == component ? shape(k, x) : 0.;
        }
        return a;
      });
      BilinearForm laplace(phi, v);
      auto integral = Integral(metric * Grad(phi), Grad(v));
      integral.setOrder(4);
      laplace = integral;
      laplace.assemble();
      const Eigen::Matrix<Real, 6, 6> tensor =
        transform.transpose() * laplace.getOperator() * transform;
      std::cout << tensor << '\n';
    }
  }
  return !std::cout;
}
