/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/Hurd.cpp
 * @brief Predict the Fig. 12 plate drops from the release height.
 *
 * Arguments are a unit half-ball mesh, release height in m, maximum
 * step and duration in microseconds, plate penalty in G/R, and optionally
 * the Q2 connectivity. The wall is at z = -1 in reference radius units.
 */
#include "Ball.h"

namespace FreeSurface
{
  class DryDrop
  {
    public:
      /// Check the transient branch against equibiaxial stretch in A23.
      static void check()
      {
        Hurd network(1);
        constexpr Real stretch = 1.25, dt = 1.e-7;
        Tensor F = Tensor::Identity();
        F(0, 0) = F(1, 1) = stretch;
        F(2, 2) = 1 / (stretch * stretch);
        const Tensor P = network.stress(0, F, F, dt);
        const Real exact = Hurd::rate * Hurd::G / (2 * Hurd::referenceStress) *
          std::pow(Hurd::offset, Hurd::exponent) *
          (stretch * stretch - std::pow(stretch, -4));
        // Re-evaluating the stage must not advance plastic stretch.
        if ((P - network.stress(0, F, F, dt)).norm() != 0 ||
          std::abs((P * F.transpose()).trace()) > 1.e-12)
          Alert::Exception() << "Invalid trial stress." << Alert::Raise;
        network.commit();
        const Real observed = -std::log(network.metric(0)(0, 0)) / (2 * dt);
        // Initial derivative estimated over dt, permitting first-order error.
        if (std::abs(observed / exact - 1) > 1.e-4)
          Alert::Exception() << "A23 mismatch." << Alert::Raise;
        std::cout << "A23 " << observed << " reference " << exact << std::endl;
      }

      /// Advance @p ball from first touch after falling @p height metres with @p us maximum step through @p end microseconds.
      static void run(Ball& ball, Real height, Index us, Index end)
      {
        constexpr Real g = 9.81;
        const Real c = std::sqrt(Hurd::G / Hurd::massDensity);
        const Real unit = Hurd::R / c;
        ball.m_network.emplace(ball.m_quadratic.empty() ? ball.m_cells.size()
                                                       : ball.m_quadratic.size());
        Field X = ball.m_X, V = Field::Zero(3, X.cols()), load = V, U;
        V.row(2).setConstant(-std::sqrt(2 * g * height) / c);
        load.row(2).setConstant(-g * unit / c);
        std::ofstream out("history.csv");
        out << "time,width,width_y,bottom,vz,jmin,jmax,iterations,residual,halvings\n"
            << std::setprecision(16);
        Real change = 0, dissipation = 0;
        size_t iterations = 0;
        Index failures = 0;
        // Same 1024 possible subdivisions per nominal interval as Entry.
        constexpr Index subdivisions = 1024;
        const Index ticks = us * subdivisions, last = end * subdivisions;
        for (Index t = 0;;)
        {
          Real low = 1, high = 1;
          ball.integrate([&](const auto& K) {
            const Real J = K.deformation(X).determinant();
            if (!(J > 0))
              Alert::Exception() << "Inverted endpoint." << Alert::Raise;
            low = std::min(low, J);
            high = std::max(high, J);
            return true;
          });
          out << t * 1.e-6 / subdivisions << ','
              << (X.row(0).maxCoeff() - X.row(0).minCoeff()) / 2 << ','
              << X.row(1).maxCoeff() << ',' << (1 + X.row(2).minCoeff()) * Hurd::R
              << ',' << c * V.row(2).dot(ball.m_mass) / ball.m_mass.sum() << ','
              << low << ',' << high << ',' << iterations << ',' << change << ','
              << failures << std::endl;
          if (!out)
            Alert::Exception() << "Failed to write drop." << Alert::Raise;
          if (t == last)
            break;
          Index count = std::min(ticks - t % ticks, last - t);
          while (!ball.advance(X, V, load, count * 1.e-6 / (subdivisions * unit),
            dissipation, iterations, change, U))
          {
            if (count == 1)
              Alert::Exception() << "Exhausted material bisections." << Alert::Raise;
            ++failures;
            count /= 2;
          }
          t += count;
        }
      }
  };
}

int main(int argc, char** argv)
{
  using namespace Rodin;
  using namespace FreeSurface;
  try
  {
    DryDrop::check();
    if (argc == 1)
      return EXIT_SUCCESS;
    if (argc != 6 && argc != 7)
      Alert::Exception() << "Expected mesh height dt_us end_us penalty [bricks]." << Alert::Raise;
    const Real height = std::stod(argv[2]), wall = std::stod(argv[5]);
    const Index dt = std::stoul(argv[3]), end = std::stoul(argv[4]);
    if (!(height > 0 && wall > 0 && dt && end))
      Alert::Exception() << "Expected positive drop inputs." << Alert::Raise;
    MMG::Mesh mesh;
    mesh.load(argv[1], IO::FileFormat::MEDIT);
    Ball ball(mesh, true, wall, 64, 0, 6, argc == 7 ? argv[6] : nullptr);
    DryDrop::run(ball, height, dt, end);
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}
