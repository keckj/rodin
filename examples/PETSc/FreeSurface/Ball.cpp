/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/Ball.cpp
 * @brief Incompressible material motion on groups of affine tetrahedra.
 *
 * Arguments are a unit-radius MEDIT ball (one positive tag per pressure
 * group), case, step in seconds, number of steps, speed in m/s (rad/s
 * for spin), wall stiffness in G/R, extra volume stiffness in G and
 * output stride (zero disables snapshots), optional Kelvin-Voigt viscosity in Pa s
 * and contact quadrature degree (defaults 0 and 6). Append -half for symmetry
 * across y = 0. Cases are mode, spin, free, drift, wall, oblique and patch.
 */
#include "Ball.h"

namespace FreeSurface
{
  void Ball::run(const MMG::Mesh& mesh, StringView name, Real dt, size_t steps,
    Real speed, size_t stride)
  {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    const Real omega = speed * radius / wave;
    const Real energy = shear * radius * radius * radius;
    const Real mass = m_mass.sum();
    const Index n = m_X.cols();
    Field X = m_X, V = Field::Zero(3, n), mode = V, load = V;
    if (name == "mode")
    {
      // Lowest positive root of the traction determinant for degree two.
      constexpr Real k = 2.665622189235568;
      const Real A =
        (2 * k * std::sph_bessel(1, k) - (16 - k * k) * std::sph_bessel(2, k)) / 2;
      for (Index i = 0; i < n; ++i)
      {
        const Real r = X.col(i).norm();
        if (r == 0)
          continue;
        const Vec e = X.col(i) / r;
        const Real t = k * r, j = std::sph_bessel(2, t),
                   d = t * std::sph_bessel(1, t) - 3 * j;
        mode.col(i) = (2 * A * r + 6 * j / r) * (3 * e.z() * e.z() - 1) / 2 * e +
          (A * r + (j + d) / r) * 3 * e.z() * (Vec::UnitZ() - e.z() * e);
      }
      mode /= mode.colwise().norm().maxCoeff();
      V = (speed / wave) * mode;
    }
    else if (name == "patch")
    {
      // Uniform extension by a factor of two with exact nominal tractions.
      constexpr Real stretch = 2;
      Tensor F = Tensor::Identity() / std::sqrt(stretch);
      F(2, 2) = stretch;
      X = F * m_X;
      const Tensor P = F - F.inverse().transpose();
      const BoundaryNormal normal(mesh);
      P1 space(mesh);
      for (auto face = mesh.getBoundary(); face; ++face)
      {
        const Point x(*face, Polytope::Traits(face->getGeometry()).getCentroid());
        const auto a = normal(x);
        const Vec traction = P * Vec(a[0], a[1], a[2]);
        for (Index i : space.getDOFs(2, face->getIndex()))
          load.col(i) += face->getMeasure() * traction / (3 * m_mass[i]);
      }
    }
    else if (name == "spin" || name == "free")
    {
      V.row(0) = omega * X.row(2);
      V.row(2) = -omega * X.row(0);
    }
    else if (name == "oblique" || name == "wall" || name == "drift")
    {
      constexpr Real angle = 32 * std::numbers::pi_v<Real> / 180;
      V.row(0).setConstant(name == "oblique" ? speed * std::cos(angle) / wave : 0);
      V.row(2).setConstant(-speed * (name == "oblique" ? std::sin(angle) : 1) / wave);
    }
    else
      Alert::Exception() << "Unknown experiment." << Alert::Raise;

    std::ofstream out("history.csv");
    out << "step,time,iterations,vx,vy,vz,Lx,Ly,Lz,height,width,gap,quadrature_gap,"
           "kinetic,elastic,contact,jmin,jmax,jrms,macro,strain,mode,change,wall,"
           "dissipated\n"
        << std::setprecision(16);
    std::ofstream dump("position.bin", std::ios::binary);
    std::cout << n << " nodes, " << m_cells.size() << " tetrahedra, " << m_volume.size()
              << " pressures, volume " << std::setprecision(16) << mass << std::endl;
    Field U = V;
    Real dissipated = 0;
    // Bisect rejected intervals. Return to the requested grid at aligned ticks.
    constexpr size_t ticks = 1024;
    size_t time = 0, interval = ticks;
    for (size_t step = 0;; ++step)
    {
      size_t iterations = 0;
      Real change = 0;
      if (step)
      {
        Real h;
        const auto attempt = [&]() {
          h = (wave * dt / radius) * interval / ticks;
          return advance(
            X, V, load, h, dissipated, iterations, change, U, name == "spin", omega);
        };
        while (!attempt())
        {
          if (interval == 1)
          {
            Alert::Exception() << "Stage " << step << " exhausted subdivisions."
                               << Alert::Raise;
          }
          interval /= 2;
        }
        time += interval;
        if (interval < ticks && time % (2 * interval) == 0)
          interval *= 2;
      }
      Vector defect = Vector::Zero(m_volume.size());
      Real elastic = 0, jmin = std::numeric_limits<Real>::max(), jmax = 0, square = 0,
           strain = 0;
      for (const auto& K : m_cells)
      {
        const Tensor F = K.deformation(X);
        const Real J = F.determinant();
        if (!(J > 0))
          Alert::Exception() << "Inverted endpoint at " << step << Alert::Raise;
        strain = std::max(strain, (F.transpose() * F - Tensor::Identity()).norm());
        jmin = std::min(jmin, J);
        jmax = std::max(jmax, J);
        defect[K.group] += K.volume * (J - 1);
        square += K.volume * (J - 1) * (J - 1);
        elastic += K.volume *
          ((F.squaredNorm() - 3) / 2 - std::log(J) +
            m_bulk * (J - 1) * (J - 1) * (1 + 1 / J) / 4);
      }
      Real contact = 0, gap = std::numeric_limits<Real>::max();
      for (const auto& s : m_skin)
      {
        const Real y = s.height(X);
        gap = std::min(y, gap);
        if (y < 0)
          contact += s.area * m_wall * y * y / 2;
      }
      const Vec mean = wave / mass * (V * m_mass);
      Vec angular = Vec::Zero();
      Real kinetic = 0, amplitude = 0;
      for (Index i = 0; i < n; ++i)
      {
        angular += m_mass[i] * Vec(X.col(i)).cross(Vec(V.col(i)));
        kinetic += m_mass[i] * V.col(i).squaredNorm() / 2;
        amplitude += m_mass[i] * mode.col(i).dot(X.col(i) - m_X.col(i));
      }
      const auto span = [&](
                          Index j) { return X.row(j).maxCoeff() - X.row(j).minCoeff(); };
      out << step << ',' << time * dt / ticks << ',' << iterations;
      for (Index i = 0; i < 3; ++i)
        out << ',' << mean[i];
      for (Index i = 0; i < 3; ++i)
        out << ',' << angular[i] * energy * radius / wave;
      out << ',' << radius * span(2) << ',' << radius * span(0) << ','
          << radius * (1 + X.row(2).minCoeff()) << ',' << radius * gap << ','
          << energy * kinetic << ',' << energy * elastic << ',' << energy * contact << ','
          << jmin << ',' << jmax << ',' << std::sqrt(square / mass) << ','
          << (defect.array() / m_volume.array()).abs().maxCoeff() << ',' << strain << ','
          << amplitude / mass << ',' << change << ','
          << std::chrono::duration<Real>(Clock::now() - start).count() << ','
          << energy * dissipated << std::endl;
      if (stride && time % (ticks * stride) == 0)
        dump.write(reinterpret_cast<const char*>(X.data()), X.size() * sizeof(Real));
      if (time == ticks * steps)
        break;
    }
  }
}

int main(int argc, char** argv)
{
  using namespace Rodin;
  try
  {
    if (argc < 9 || argc > 11)
    {
      Alert::Exception()
        << "Expected mesh case dt steps speed stiffness bulk stride [viscosity [order]]."
        << Alert::Raise;
    }
    if (!(std::stod(argv[3]) > 0))
      Alert::Exception() << "Expected a positive time step." << Alert::Raise;
    MMG::Mesh mesh;
    mesh.load(argv[1], IO::FileFormat::MEDIT);
    StringView name(argv[2]);
    const bool half = name.ends_with("-half");
    if (half)
      name.remove_suffix(5);
    FreeSurface::Ball ball(mesh, half, std::stod(argv[6]), std::stod(argv[7]),
      argc > 9 ? std::stod(argv[9]) : 0, argc > 10 ? std::stoul(argv[10]) : 6);
    ball.run(mesh, name, std::stod(argv[3]), std::stoul(argv[4]), std::stod(argv[5]),
      std::stoul(argv[8]));
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}
