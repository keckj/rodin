/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "Shell.h"

namespace Entry
{
  /// Project the fully flooded, linear pressure impulse onto a spherical harmonic.
  class Flood
  {
    public:
      /// @returns Impulse coefficient for Legendre degree @p degree and pitch @p h.
      static Real coefficient(Index degree, Real h)
      {
        Water w;
        w.m_scheme = 35;
        w.m_body = nullptr;
        w.m_inverse = 0;
        w.m_dt = 1;
        w.mesh(h, 2 * h, false, 4);
        const auto y = [degree](Real z) { return degree == 1 ? z : (3 * z * z - 1) / 2; };
        std::vector<Index> candidates;
        std::vector<bool> fixed(w.m_nodes.size());
        for (const auto& p : w.m_ports)
          fixed[p.i] = true;
        const auto radii = grid(1, 4, 2 * h, 1.16, 1);
        for (Index i = 0; i < fixed.size(); ++i)
        {
          w.m_frame[i].setZero();
          const auto& a = w.m_nodes[i];
          if (fixed[i])
          {
            const Real r = radii[i / w.m_skin.size()];
            w.m_pressure[i] = y(a.level / r) / ((degree + 1) * std::pow(r, degree + 1));
          }
          else
          {
            candidates.push_back(i);
            w.m_rows[i].interior = true;
            w.m_rows[i].rhs = a.wall.norm() * y(a.level);
          }
        }
        Vec recoil = Vec::Zero();
        w.relax(candidates, recoil);
        Real load = 0, norm = 0;
        for (Index i : w.m_skin)
        {
          if (fixed[i])
            continue;
          const auto& a = w.m_nodes[i];
          load += a.wall.norm() * y(a.level) * w.m_pressure[i];
          norm += a.wall.norm() * y(a.level) * y(a.level);
        }
        return load / norm;
      }
  };

  /**
   * @brief Verify geometric conservation against independent moving triangle quadrature.
   * @param severe Prescribe a .15 axial stretch to exercise radial regridding.
   */
  void geometric(bool severe)
  {
    constexpr Real h = .1;
    auto y = grid(0, 2.4, h, 1.16, 1.6);
    auto x = y;
    for (Index i = 1; i < y.size(); ++i)
      x.insert(x.begin(), -y[i]);
    Shell shell({Line(x), Line(y), Line(grid(1, 4, 2 * h, 1.16, 1))});
    auto capacity = shell.initial(), swept = capacity, mass = capacity;
    const Index n = shell.plane();
    std::vector<Real> integral(n + mass.size()), radii(shell.rays.size());
    constexpr Index intervals = 100;
    Real minimum = 1, error = 0, rateError = 0, drift = 0;
    for (Index k = 1; k <= intervals; ++k)
    {
      const auto old = shell.positions();
      const Real t = 2 * pi * k / intervals,
                 stretch = severe ? .575 + .425 * std::cos(t) : .7 + .3 * std::cos(t);
      const Vec axis(std::sin(t), 0, std::cos(t));
      for (Index i = 0; i < radii.size(); ++i)
      {
        const Real a = axis.dot(shell.rays[i]);
        radii[i] = 1 / std::sqrt(a * a / (stretch * stretch) + (1 - a * a) * stretch);
      }
      shell.trial(radii, 1, capacity, swept);
      const auto& next = shell.positions();
      for (Index i = 0; i < integral.size(); ++i)
      {
        const auto [a, b, c, d] = shell.face(i);
        const auto triangle = [&](Index j, Index l) {
          const Vec v = (next[a] - old[a] + next[j] - old[j] + next[l] - old[l]) / 3;
          const auto rate = [&](Real u) {
            const auto p = [&](Index m) -> Vec { return (1 - u) * old[m] + u * next[m]; };
            return v.dot((p(j) - p(a)).cross(p(l) - p(a))) / 2;
          };
          return (rate(0) + 4 * rate(.5) + rate(1)) / 6;
        };
        integral[i] = triangle(b, c) + triangle(c, d);
        const Real q = i < n ? shell.wallRate[i] : swept[i - n];
        rateError = std::max(
          rateError, std::abs(integral[i] - q) / shell.initial()[i < n ? i : i - n]);
      }
      for (Index i = 0; i < mass.size(); ++i)
      {
        mass[i] += integral[i + n] - integral[i];
        minimum = std::min(minimum, capacity[i] / shell.initial()[i]);
        error = std::max(error, std::abs(mass[i] - capacity[i]) / shell.initial()[i]);
        if (k == intervals)
          drift = std::max(drift, std::abs(capacity[i] / shell.initial()[i] - 1));
      }
      shell.commit();
    }
    std::cout << "duals,min_ratio,rate_error,uniform_error,drift,repairs\n"
              << mass.size() << ',' << minimum << ',' << rateError << ',' << error << ','
              << drift << ',' << shell.repairs() << std::endl;
    if (severe && !shell.repairs())
      Alert::Exception() << "No radial repairs exercised." << Alert::Raise;
    if (!(minimum > 0 && std::max({error, drift, rateError}) < 1.e-10))
      Alert::Exception() << "Geometric conservation failed." << Alert::Raise;
  }
}

int main(int argc, char** argv)
{
  using namespace Entry;
  std::cout << std::setprecision(16);
  if (argc == 1 || StringView(argv[1]) == "severe")
    geometric(argc != 1);
  else
  {
    const Real h = std::stod(argv[1]);
    std::cout << "pitch,dipole,quadrupole\n"
              << h << ',' << Flood::coefficient(1, h) << ',' << Flood::coefficient(2, h)
              << std::endl;
  }
}
