/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#include <iomanip>
#include <Eigen/SparseCholesky>
#include <Rodin/Alert.h>
#include "Water.h"

namespace Entry
{
  void impulse(int n, bool half, bool steady = false)
  {
    const Real h = pi / (2 * n);
    // Match the exact exterior dipole at the outer boundary.
    const Real outer = 8;
    Grid grid(n, h, outer, false, h);
    const int width = half ? n : 2 * n + 1;
    const int size = (grid.layers - 1) * width;
    Eigen::VectorXd rhs = Eigen::VectorXd::Zero(size);
    for (int i = 0; i < width; ++i)
      rhs[i] = grid.nodes[i].wall;
    std::vector<Eigen::Triplet<Real>> entries;
    for (const auto& f : grid.faces)
    {
      for (auto [a, b] : { std::pair(f.a, f.b), std::pair(f.b, f.a) })
      {
        const int i = a % grid.stride, j = a / grid.stride;
        if (i >= width || j >= grid.layers - 1)
          continue;
        const int row = i + width * j;
        entries.emplace_back(row, row, f.stiffness);
        if (b % grid.stride >= width)
          continue;
        if (b / grid.stride == grid.layers - 1)
          rhs[row] += f.stiffness * grid.nodes[b].y / (2 * outer * outer * outer);
        else
          entries.emplace_back(row, b % grid.stride + width * (b / grid.stride), -f.stiffness);
      }
    }
    Eigen::SparseMatrix<Real> A(size, size);
    A.setFromTriplets(entries.begin(), entries.end());
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<Real>> solver(A);
    const Eigen::VectorXd p = solver.solve(rhs);
    if (solver.info() != Eigen::Success)
      Alert::Exception() << "Dipole solve failed." << Alert::Raise;
    if (steady)
    {
      Real drag = 0, error = 0, suction = 0, gap = 0, minimum = 0;
      for (int i = 0; i < width; ++i)
      {
        const Real theta = i * h;
        const Real tangent = i && i + 1 < width ?
          std::sin(theta) - (p[i + 1] - p[i - 1]) / (2 * h) : 0;
        // Nonuniform one-sided derivative at unit radius.
        const Real span = h * (2 + h);
        const Real normal = ((p[i + width] - p[i]) * span / h -
                             (p[i + 2 * width] - p[i]) * h / span) / (span - h);
        const Real cp = 1 - tangent * tangent;
        gap = std::max(gap, std::abs(normal + std::cos(theta)));
        error = std::max(error, std::abs(cp - 1 + 2.25 * std::pow(std::sin(theta), 2)));
        minimum = std::min(minimum, cp);
        drag += cp * grid.nodes[i].wall / pi;
        if (cp < 0 && i < n)
          suction += cp * grid.nodes[i].wall / pi;
      }
      std::cout << "steady " << n << " " << error << " " << minimum << " "
                << drag << " " << gap << " " << suction << std::endl;
      return;
    }
    Real mass = 0;
    for (int i = 0; i < width; ++i)
      mass += grid.nodes[i].wall * p[i];
    std::cout << "mass " << n << " " << half << " " << size << " " << mass << " "
              << mass - pi * (half ? 1 : 2) / 3 << " " << (A * p - rhs).norm() << std::endl;
  }
}

int main(int argc, char** argv)
{
  std::cout << std::setprecision(16);
  if (argc == 11)
  {
    Entry::Water water(std::stoi(argv[1]), std::stod(argv[2]), std::stod(argv[3]),
                       std::stoi(argv[4]), std::stod(argv[5]), std::stod(argv[6]),
                       std::stoi(argv[7]), argv[8]);
    water.run(std::stod(argv[9]), std::stod(argv[10]));
    return 0;
  }
  if (argc == 2 && std::string(argv[1]) == "steady")
  {
    for (int n : { 20, 40, 80, 160, 320 })
      Entry::impulse(n, false, true);
    return 0;
  }
  if (argc != 1)
    return 1;
  for (int n : { 20, 40, 80, 160, 320 })
  {
    Entry::impulse(n, false);
    Entry::impulse(n, true);
  }
}
