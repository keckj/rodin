/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "../Ball.h"

namespace FreeSurface
{
  /**
   * @brief A flooded quadrupole coupled to the free mixed ball.
   *
   * ## Architecture
   *
   * Surface quadrature defines the polar speed functional b.
   * The returned pressure impulse is parallel to its transpose.
   * A scalar secant iteration closes the two-way acceleration response.
   */
  class WetMode
  {
    public:
      /// @param ball Undamped half ball. @param coefficient Flooded pressure coefficient.
      static void run(Ball& ball, Real coefficient)
      {
        constexpr Real seconds = 25.e-6, excitation = .001;
        constexpr Index steps = 1600;
        const Real dt = seconds * wave / radius;
        const Real added = 2 * std::numbers::pi * rho * coefficient / 5;
        Field x = ball.m_X, v = x, b = Field::Zero(3, x.cols());
        v.topRows(2) *= -.5;
        v *= excitation / wave;
        Real norm = 0;
        for (const auto& t : ball.m_faces)
        {
          const Vec e = x.col(t[1]) - x.col(t[0]), f = x.col(t[2]) - x.col(t[0]);
          const Real area = e.cross(f).norm() / 6;
          for (Index i : t)
          {
            const Real y = (3 * x(2, i) * x(2, i) - 1) / 2;
            b.col(i) += area * y * x.col(i);
            norm += area * y * y;
          }
        }
        b /= norm;
        const auto speed = [&](const Field& velocity) {
          return b.cwiseProduct(velocity).sum();
        };
        std::ofstream out("mode.csv");
        out << "time,amplitude,speed,energy,iterations,residual\n"
            << std::setprecision(16);
        Index count = 0;
        Real residual = 0;
        for (Index step = 0; step <= steps; ++step)
        {
          Real energy =
            (v.colwise().squaredNorm().dot(ball.m_mass) + added * speed(v) * speed(v)) /
            2;
          ball.integrate([&](const auto& cell) {
            const Tensor F = cell.deformation(x);
            const Real J = F.determinant();
            energy += cell.volume *
              ((F.squaredNorm() - 3) / 2 - std::log(J) +
                ball.m_bulk * (J - 1) * (J - 1) * (1 + 1 / J) / 4);
            return true;
          });
          out << seconds * step << ',' << speed(x - ball.m_X) << ',' << speed(v) << ','
              << energy << ',' << count << ',' << residual << std::endl;
          if (step == steps)
            break;
          Real impulse = 0, previous = 0, last = 0;
          constexpr Index limit = 12; // Nearly linear at small amplitude.
          constexpr Real tolerance = 1.e-12; // In units of solid momentum.
          for (count = 1;; ++count)
          {
            Field y = x, u = v, stage, acceleration = impulse / dt * b;
            for (Index d = 0; d < 3; ++d)
            {
              acceleration.row(d).array() *= ball.m_inverse[d].array().transpose();
            }
            Index iterations;
            Real change, loss = 0;
            if (!ball.advance(y, u, acceleration, dt, loss, iterations, change, stage))
              Alert::Exception() << "Rejected modal step." << Alert::Raise;
            residual = impulse + added * speed(u - v);
            if (std::abs(residual) < tolerance)
            {
              x = y;
              v = u;
              break;
            }
            if (count >= limit || (count > 1 && residual == last))
              Alert::Exception() << "Added mass iteration failed." << Alert::Raise;
            const Real next = count == 1
              ? -residual
              : impulse - residual * (impulse - previous) / (residual - last);
            previous = impulse;
            last = residual;
            impulse = next;
          }
        }
      }
  };
}

int main(int argc, char** argv)
{
  using namespace Rodin;
  if (argc != 2)
    return EXIT_FAILURE;
  MMG::Mesh mesh;
  mesh.load("../../../ball4h.mesh", IO::FileFormat::MEDIT);
  FreeSurface::Ball ball(mesh, true, 0, 64, 0, 6);
  FreeSurface::WetMode::run(ball, std::stod(argv[1]));
}
