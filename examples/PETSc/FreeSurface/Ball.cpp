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
 * across y = 0. A final .hex file selects Q2/P0 volume integration.
 * Cases are mode, spin, free, drift, wall, oblique, patch and
 * replay. The last reads pressure.bin in native Real format. Supply the face
 * count, sample count and period in seconds, then sorted zero-based triples of
 * P1 indices in lexicographic order. Each interval contains one triple per
 * face of signed nodal pressure moments divided by twice the area and G.
 * The sign is negative for positive pressure on an outward-oriented triple.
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
      const Tensor P = m_scale * (F - F.inverse().transpose());
      if (!m_quadratic.empty())
      {
        // Integrate the prescribed nominal traction on each curved
        // reference face. Opposite contributions cancel on shared faces.
        constexpr auto type = Polytope::Type::Quadrilateral;
        constexpr Index points = 3; // Q2 test times the oriented area vector.
        const auto& q = QF::QuadratureFormula::get<QF::GaussLegendre>(type, points);
        const H1Element<2, Real> face(type), cell(Polytope::Type::Hexahedron);
        const auto& basis = face.getTabulation(q);
        Index previous = m_volume.size();
        for (const auto& K : m_quadratic)
        {
          if (K.group == previous)
            continue;
          previous = K.group;
          for (Index k = 0; k < 3; ++k)
          {
            for (Real side : {0., 1.})
            {
              std::array<Index, 9> ids;
              for (Index i = 0; i < ids.size(); ++i)
              {
                Math::SpatialPoint u{{0., 0., 0.}};
                u[k] = side;
                u[(k + 1) % 3] = face.getNode(i)[0];
                u[(k + 2) % 3] = face.getNode(i)[1];
                ids[i] = K.nodes.at(cell.getNodeIndex(u).value());
              }
              for (Index j = 0; j < q.getSize(); ++j)
              {
                Vec a = Vec::Zero(), b = Vec::Zero();
                for (Index i = 0; i < ids.size(); ++i)
                {
                  const auto d = basis.getGradient(j, i);
                  a += d[0] * m_X.col(ids[i]);
                  b += d[1] * m_X.col(ids[i]);
                }
                const Vec force = (2 * side - 1) * q.getWeight(j) * P * a.cross(b);
                for (Index i = 0; i < ids.size(); ++i)
                  load.col(ids[i]) += basis.getBasis(j, i) * force / m_mass[ids[i]];
              }
            }
          }
        }
      }
      else
      {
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
      // The reaction on the symmetry cut is not an imposed acceleration.
      for (Index i = 0; i < n; ++i)
      {
        if (m_inverse[1][i] == 0)
          load(1, i) = 0;
      }
    }
    else if (name == "spin" || name == "free")
    {
      V.row(0) = omega * X.row(2);
      V.row(2) = -omega * X.row(0);
    }
    else if (name == "oblique" || name == "wall" || name == "drift" || name == "replay")
    {
      constexpr Real angle = 32 * std::numbers::pi_v<Real> / 180;
      const bool oblique = name == "oblique" || name == "replay";
      V.row(0).setConstant(oblique ? speed * std::cos(angle) / wave : 0);
      V.row(2).setConstant(-speed * (oblique ? std::sin(angle) : 1) / wave);
    }
    else
      Alert::Exception() << "Unknown experiment." << Alert::Raise;

    Real period = 0;
    std::vector<Field> pressure;
    if (name == "replay")
    {
      std::ifstream file("pressure.bin", std::ios::binary);
      const auto read = [&](auto& a) {
        if (!file.read(reinterpret_cast<char*>(a.data()), a.size() * sizeof(Real)))
          Alert::Exception() << "Incomplete pressure table." << Alert::Raise;
      };
      Vec header;
      read(header);
      period = header[2];
      if (!header.allFinite() || header[0] != m_faces.size() ||
        !(period > 0 && header[1] >= 1 && header[1] == std::floor(header[1])) ||
        !(dt * steps <= period * header[1] * (1 + std::numeric_limits<Real>::epsilon())))
        Alert::Exception() << "Pressure table dimensions or duration." << Alert::Raise;
      for (auto& f : m_faces)
        std::sort(f.begin(), f.end());
      std::sort(m_faces.begin(), m_faces.end());
      for (const auto& f : m_faces)
      {
        Vec nodes;
        read(nodes);
        for (Index j = 0; j < 3; ++j)
        {
          if (nodes[j] != f[j])
            Alert::Exception() << "Pressure trace mismatch." << Alert::Raise;
        }
      }
      // Each column multiplies the cross product of the two current edges.
      for (Index i = 0; i < header[1]; ++i)
      {
        read(pressure.emplace_back(3, m_faces.size()));
        if (!pressure.back().allFinite())
          Alert::Exception() << "Nonfinite pressure sample." << Alert::Raise;
      }
    }
    std::ofstream out("history.csv");
    out << "step,time,iterations,vx,vy,vz,Lx,Ly,Lz,height,width,gap,quadrature_gap,"
           "kinetic,elastic,contact,jmin,jmax,jrms,macro,strain,mode,change,wall,"
           "dissipated,work,ix,iz,ly_load,attack,lambda,failures,self\n"
        << std::setprecision(16);
    std::ofstream dump("position.bin", std::ios::binary);
    std::cout << n << " nodes, " << m_cells.size() << " tetrahedra, " << m_volume.size()
              << " pressures, volume " << std::setprecision(16) << mass << std::endl;
    Field U = V;
    Real dissipated = 0;
    Real work = 0, torque = 0;
    Vec impulse = Vec::Zero();
    Index failures = 0;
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
          if (!pressure.empty())
          {
            const Real t = (time + interval * Real(0.5)) * dt / (ticks * period);
            const Index i = std::min<Index>(t, pressure.size() - 1);
            m_pressure = pressure[i];
          }
          return advance(
            X, V, load, h, dissipated, iterations, change, U, name == "spin", omega);
        };
        while (!attempt())
        {
          ++failures;
          if (interval == 1)
          {
            Alert::Exception() << "Stage " << step << " exhausted subdivisions."
                               << Alert::Raise;
          }
          interval /= 2;
        }
        if (!pressure.empty())
        {
          impulse += h * (load * m_mass);
          for (Index i = 0; i < n; ++i)
          {
            const Vec mid = X.col(i) - h / 2 * U.col(i);
            work += h * m_mass[i] * U.col(i).dot(load.col(i));
            torque += h * m_mass[i] * mid.cross(Vec(load.col(i))).y();
          }
        }
        time += interval;
        if (interval < ticks && time % (2 * interval) == 0)
          interval *= 2;
      }
      Vector defect = Vector::Zero(m_volume.size());
      Real elastic = 0, jmin = std::numeric_limits<Real>::max(), jmax = 0, square = 0,
           strain = 0;
      integrate([&](const auto& K) {
        const Tensor F = K.deformation(X);
        const Real J = F.determinant();
        if (!(J > 0))
          Alert::Exception() << "Inverted endpoint at " << step << Alert::Raise;
        strain = std::max(strain, (F.transpose() * F - Tensor::Identity()).norm());
        jmin = std::min(jmin, J);
        jmax = std::max(jmax, J);
        defect[K.group] += K.volume * (J - 1);
        square += K.volume * (J - 1) * (J - 1);
        elastic += m_scale * K.volume *
          ((F.squaredNorm() - 3) / 2 - std::log(J) +
            m_bulk * (J - 1) * (J - 1) * (1 + 1 / J) / 4);
        return true;
      });
      Real contact = 0, gap = std::numeric_limits<Real>::max();
      for (const auto& s : m_skin)
      {
        const Real y = s.height(X);
        gap = std::min(y, gap);
        if (y < 0)
          contact += s.area * m_wall * y * y / 2;
      }
      const Vec mean = wave / mass * (V * m_mass);
      Vec centre = X * m_mass / mass;
      centre.y() = 0;
      const Field q = X.colwise() - centre;
      Tensor inertia = q * m_mass.asDiagonal() * q.transpose();
      inertia(0, 1) = inertia(1, 0) = inertia(1, 2) = inertia(2, 1) = 0;
      const Vec values = Eigen::SelfAdjointEigenSolver<Tensor>(inertia).eigenvalues();
      const Real stretch = std::pow(values[2] * values[1], 0.25) *
        std::sqrt(3 / m_X.colwise().squaredNorm().dot(m_mass));
      const Real attack = std::atan2(2 * inertia(0, 2), inertia(0, 0) - inertia(2, 2)) *
        90 / std::numbers::pi_v<Real>;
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
          << energy * dissipated << ',' << energy * work << ','
          << energy / wave * impulse.x() << ',' << energy / wave * impulse.z() << ','
          << energy * radius / wave * torque << ',' << attack << ',' << stretch << ','
          << failures << ',' << energy * m_selfEnergy << std::endl;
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
    if (argc < 9 || argc > 12)
    {
      Alert::Exception() << "Expected mesh case dt steps speed stiffness bulk stride "
                            "[viscosity [order [bricks]]]."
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
      argc > 9 ? std::stod(argv[9]) : 0, argc > 10 ? std::stoul(argv[10]) : 6,
      argc > 11 ? argv[11] : nullptr);
    ball.run(mesh, name, std::stod(argv[3]), std::stoul(argv[4]), std::stod(argv[5]),
      std::stoul(argv[8]));
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}
