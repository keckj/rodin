/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "../L1/Water.h"
#include <Eigen/LU>

namespace Entry
{
  /// Ray intersections with a continuous piecewise affine shear of a half box.
  std::vector<Real> cuts(Real shear, const Vec& ray)
  {
    constexpr Real tolerance = 1.e-12; // Identify shared edges.
    std::vector<Real> hits;
    const auto triangle = [&](Vec a, Vec b, Vec c) {
      Eigen::Matrix3d matrix;
      matrix << b - a, c - a, -ray;
      if (std::abs(matrix.determinant()) < tolerance)
        return;
      const Vec q = matrix.inverse() * (-a);
      if (q.x() >= -tolerance && q.y() >= -tolerance && q.x() + q.y() <= 1 + tolerance &&
        q.z() > 0)
        hits.push_back(q.z());
    };
    const auto point = [=](Real x, Real y, Real z) {
      return Vec(x + shear * (std::max(0., z - .5) - 1. / 16), y, z);
    };
    const auto quad = [&](Vec a, Vec b, Vec c, Vec d) {
      triangle(a, b, c);
      triangle(a, c, d);
    };
    for (Real z : {-1., 1.})
      quad(point(-1, 0, z), point(1, 0, z), point(1, 1, z), point(-1, 1, z));
    for (Real lo : {-1., .5})
    {
      const Real hi = lo < 0 ? .5 : 1;
      for (Real x : {-1., 1.})
        quad(point(x, 0, lo), point(x, 1, lo), point(x, 1, hi), point(x, 0, hi));
      quad(point(-1, 1, lo), point(1, 1, lo), point(1, 1, hi), point(-1, 1, hi));
    }
    std::sort(hits.begin(), hits.end());
    hits.erase(std::unique(hits.begin(), hits.end(),
                 [=](Real a, Real b) { return std::abs(a - b) < tolerance; }),
      hits.end());
    return hits;
  }

  /// Integrate the constant state in each liquid interval using ξ = r³/3.
  void verify()
  {
    constexpr Real outer = 4;
    constexpr Real tolerance = 1.e-10;
    const Vec ray(2, .5, 1);
    auto volume = [](Real r) { return r * r * r / 3; };
    Real previous = 0, initial = 0, total = 0;
    bool first = true;
    std::cout << "shear,hits,first,last,water,outerOnly,missed,change,error\n";
    for (Real a : {0., 4., 0.})
    {
      const auto hits = cuts(a, ray);
      const std::vector<Real> exact =
        a == 0 ? std::vector<Real>{.5} : std::vector<Real>{.375, .625, 1};
      if (hits.size() != exact.size())
        Alert::Exception() << "Incorrect crossing count." << Alert::Raise;
      Real amount = 0, error = 0;
      for (Index i = 0; i < hits.size(); i += 2)
      {
        const Real lo = volume(hits[i] * ray.norm());
        const Real hi = volume(i + 1 == hits.size() ? outer : hits[i + 1] * ray.norm());
        const Line line({lo, (lo + hi) / 2, hi});
        for (Real w : line.mass)
          amount += w;
      }
      for (Index i = 0; i < exact.size(); ++i)
        error = std::max(error, std::abs(hits[i] - exact[i]));
      const Real outside = volume(outer) - volume(hits.back() * ray.norm());
      const Real expected = a == 0
        ? 0
        : (std::pow(.625, 3) - std::pow(.375, 3)) * std::pow(ray.norm(), 3) / 3;
      error = std::max(error, std::abs(amount - outside - expected));
      // Exact signed boundary sweep from the independent analytical crossings.
      const Real current = volume(outer) - volume(exact.back() * ray.norm()) + expected;
      if (first)
      {
        previous = initial = current;
        total = amount;
        first = false;
      }
      total += current - previous;
      error = std::max(error, std::abs(amount - total));
      std::cout << std::setprecision(16) << a << ',' << hits.size() << ',' << hits.front()
                << ',' << hits.back() << ',' << amount << ',' << outside << ','
                << amount - outside << ',' << current - previous << ',' << error << '\n';
      previous = current;
      if (error > tolerance || (a == 0 && std::abs(total - initial) > tolerance))
        Alert::Exception() << "Cut interval error." << Alert::Raise;
    }
  }
}

int main()
{
  Entry::verify();
}
