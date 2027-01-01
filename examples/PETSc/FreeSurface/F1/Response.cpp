/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "../S1/Material.h"
#include <iomanip>
#include <iostream>

namespace FreeSurface
{
  /**
   * @brief Constrained normal response to a unit pressure impulse on each triangle.
   *
   * Use the S1 nonlinear material at rest, including the free translation.
   * For interface load L and constrained inverse mass H return L^T H L.
   * Reapply a combined load separately to verify work and momentum.
   */
  void response()
  {
    constexpr Real speed = 10; // Reference speed in m/s for the flooded impulse.
    Material ball(speed, false);
    ball.project();
    const auto& skin = ball.faces;
    Field normals(3, skin.size());
    std::cout << std::setprecision(17) << skin.size() << ' ' << ball.mass.sum() << '\n';
    for (Index i = 0; i < skin.size(); ++i)
    {
      const auto f = skin[i];
      const Vec a = ball.x.col(f[0]), b = ball.x.col(f[1]), c = ball.x.col(f[2]);
      Vec area = (b - a).cross(c - a) / 2;
      if (area.dot(a) > 0)
        area *= -1;
      normals.col(i) = area;
      for (Index j : f)
        std::cout << j << ' ';
      std::cout << area.transpose() << '\n';
    }
    const auto apply = [&](const Vector& p) {
      Field load = Field::Zero(3, ball.x.cols());
      for (Index i = 0; i < skin.size(); ++i)
      {
        for (Index j : skin[i])
          load.col(j) += p[i] * normals.col(i) / 3;
      }
      return load;
    };
    Field mobility(skin.size(), skin.size());
    for (Index k = 0; k < skin.size(); ++k)
    {
      const Field jump = ball.response(apply(Vector::Unit(skin.size(), k)));
      for (Index i = 0; i < skin.size(); ++i)
      {
        Vec mean = Vec::Zero();
        for (Index j : skin[i])
          mean += jump.col(j) / 3;
        mobility(i, k) = normals.col(i).dot(mean);
      }
    }
    std::cout << mobility << std::endl;
    Vector p(skin.size());
    for (Index i = 0; i < skin.size(); ++i)
    {
      if (!(std::cin >> p[i]) || !(p[i] >= 0))
        Alert::Exception() << "Expected compressive face impulse." << Alert::Raise;
    }
    const Field load = apply(p);
    ball.kick(load);
    const Vec impulse = load.rowwise().sum();
    const Vec momentum = ball.v * ball.mass;
    const Real kinetic = ball.v.colwise().squaredNorm().dot(ball.mass) / 2;
    std::cout << (momentum - impulse).x() << ' ' << (momentum - impulse).z() << ' '
              << kinetic << ' ' << load.cwiseProduct(ball.v).sum() << std::endl;
  }
}

int main()
{
  FreeSurface::response();
}
