/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/Disk.cpp
 * @brief A material disk with a fitted, optionally vented fluid exterior.
 *
 * Arguments are case, radial divisions, time step, end time, excitation
 * (tip, translation, angular or impact speed) and area penalty in units of G.
 * Use the same KSP options as FreeSurface.cpp.
 */
#include <chrono>
#include <fstream>
#include <iomanip>
#include <numbers>

#include <Rodin/PETSc.h>

#include "Flow.h"

namespace FreeSurface
{
  using namespace Geometry;
  using namespace Variational;
  using Math::SpatialPoint;
  constexpr Real pi = std::numbers::pi_v<Real>;

  /**
   * @brief A disk with eight congruent sectors and a fitted outer layer.
   *
   * ## Architecture
   *
   * Ring k has 8k vertices up to the skin. Outside, rays retain their
   * angular index all the way to the exterior. The impact case leaves
   * the bottom three eighths of the circumference vented to ambient pressure.
   */
  class Disk
  {
    public:
      /**
       * @param name One of mode, euler, spin, triple, zhao, wall, cap or dry.
       * @param n Number of radial intervals in the solid.
       * @param penalty Ratio of the numerical area modulus to the shear modulus.
       */
      Disk(StringView name, size_t n, Real penalty)
        : m_name(name),
          m_n(n),
          m_penalty(penalty),
          m_benchmark(name == "zhao"),
          m_impact(name == "wall" || name == "cap" || name == "dry"),
          m_radius(m_benchmark ? 0.2 : 0.0262),
          m_center(m_benchmark ? SpatialPoint{0.5, 0.5}
                               : SpatialPoint{0, m_impact ? 1.05 * m_radius : 0})
      {
        if (n < 2 || (m_impact && n % 2) || penalty < 0 || (penalty > 0 && !m_impact) ||
          !(m_benchmark || m_impact || name == "mode" || name == "euler" ||
            name == "spin" || name == "triple"))
          Alert::Exception() << "Invalid disk experiment." << Alert::Raise;
      }

      /**
       * @param dt Requested step in seconds.
       * @param end End time in seconds.
       * @param speed Velocity scale or angular speed for spin.
       */
      void run(Real dt, Real end, Real speed) const;

    private:
      StringView m_name;
      size_t m_n;
      Real m_penalty;
      bool m_benchmark, m_impact;
      Real m_radius;
      SpatialPoint m_center;

      /// @returns Fitted positively oriented triangles with cell and face labels.
      MMG::Mesh initial() const
      {
        const size_t n = m_n, count = 8 * n;
        const size_t layers = m_benchmark          ? 2 * n
          : m_name == "spin" || m_name == "triple" ? n
          : m_impact && m_name != "dry"            ? n / 2
                                                   : 0;
        const size_t offset = m_name == "cap" ? n : (m_impact ? n / 2 : 0);
        const size_t span = m_impact ? 6 * n - 2 * offset : count;
        const size_t width = span == count ? span : span + 1;
        Mesh<Context::Local>::Builder builder;
        builder.initialize(2).nodes(1 + 4 * n * (n + 1) + layers * width);
        builder.vertex(m_center);
        const auto start = [](size_t k) { return 1 + 4 * k * (k - 1); };
        const auto triangle = [&](Index a, Index b, Index c, Attribute tag) {
          Index index;
          builder.polytope(Polytope::Type::Triangle, {a, b, c}, index);
          builder.attribute({2, index}, tag);
        };
        // Start at -45 degrees so that rays through the box corners
        // coincide with sector edges.
        const auto ray = [](size_t i, size_t k) {
          const Real angle = (pi / 4) * (Real(i) / k - 1);
          return SpatialPoint{std::cos(angle), std::sin(angle)};
        };
        for (size_t k = 1; k <= n; ++k)
        {
          for (size_t i = 0; i < 8 * k; ++i)
            builder.vertex(m_center + (m_radius * k / n) * ray(i, k));
          const auto outer = [&](Index i) { return start(k) + i % (8 * k); };
          const auto inner = [&](Index i) {
            return k == 1 ? Index(0) : start(k - 1) + i % (8 * (k - 1));
          };
          for (size_t s = 0; s < 8; ++s)
          {
            for (size_t j = 0; j < k; ++j)
            {
              const Index i = s * k + j, p = s * (k - 1) + j;
              triangle(inner(p), outer(i), outer(i + 1), Solid);
              if (j + 1 < k)
                triangle(inner(p), outer(i + 1), inner(p + 1), Solid);
            }
          }
        }
        const auto shell = [&](size_t k, Index i) {
          return k == 0 ? start(n) + (i + offset) % count
                        : start(n + 1) + (k - 1) * width + i % width;
        };
        for (size_t k = 1; k <= layers; ++k)
        {
          for (size_t i = 0; i < width; ++i)
          {
            const auto t = ray(i + offset, n);
            const Real extent = m_benchmark
              ? 0.5 / std::max(std::abs(t.x()), std::abs(t.y())) - m_radius
              : m_radius * layers / n;
            auto point = m_center + (m_radius + extent * k / layers) * t;
            if (m_impact && t.y() < 0)
              point[1] = m_center.y() + m_radius * t.y();
            builder.vertex(point);
          }
          for (size_t i = 0; i < span; ++i)
          {
            const Attribute tag =
              m_benchmark || (m_name == "triple" && k <= n / 2) ? Water : Air;
            const Index a = shell(k - 1, i), b = shell(k, i);
            const Index c = shell(k, i + 1), d = shell(k - 1, i + 1);
            if (((i + offset) / n) % 2)
            {
              triangle(a, b, c, tag);
              triangle(a, c, d, tag);
            }
            else
            {
              triangle(a, b, d, tag);
              triangle(b, c, d, tag);
            }
          }
        }
        MMG::Mesh mesh = builder.finalize();
        mesh.getConnectivity().compute(1, 2);
        mesh.getConnectivity().compute(0, 2);
        mesh.trace(
          {{{Water, Air}, Interface}, {{Water, Solid}, Skin}, {{Air, Solid}, Skin}});
        for (auto e = mesh.getBoundary(); e; ++e)
        {
          const auto& ids = e->getVertices();
          const auto t =
            mesh.getVertexCoordinates(ids[1]) - mesh.getVertexCoordinates(ids[0]);
          const Index j =
            mesh.getConnectivity().getIncidence({1, 2}, e->getIndex()).front();
          mesh.setAttribute(e.key(),
            mesh.getAttribute(2, j) == Solid ? Skin
              : m_benchmark                  ? Wall + (std::abs(t.x()) > std::abs(t.y()))
                                             : Outlet);
        }
        return mesh;
      }

      /// @returns Initial velocity at @p x with amplitude @p speed.
      SpatialPoint excitation(const Point& x, Real speed) const
      {
        if (m_impact)
          return {0, -speed};
        const auto p = x.getPhysicalCoordinates() - m_center;
        if (m_name == "triple")
          return {speed, 0};
        if (m_name == "spin")
          return {0.25 - speed * p.y(), speed * p.x()};
        if (m_benchmark)
        {
          // Zhao, Freund and Moser (2008), equation (60).
          const Real a = 2 * pi * x.x(), b = 2 * pi * x.y();
          return {speed * 2 * pi * std::sin(a) * std::cos(b),
            -speed * 2 * pi * std::cos(a) * std::sin(b)};
        }
        // Stream function (A r^2 + J_2(z r)) sin(2 phi), r in disk radii.
        constexpr Real z = 2.3538876347708397, A = -0.06019495726705121;
        const Real r = p.norm() / m_radius;
        if (r == 0)
          return {0, 0};
        const Real a = std::atan2(p.y(), p.x());
        const Real j = std::cyl_bessel_j(2, z * r);
        const Real radial = 2 * (A * r + j / r) * std::cos(2 * a);
        const Real angular =
          -(2 * A * r + z * std::cyl_bessel_j(1, z * r) - 2 * j / r) * std::sin(2 * a);
        const Real scale = speed / (2 * (A + std::cyl_bessel_j(2, z)));
        return {scale * (radial * std::cos(a) - angular * std::sin(a)),
          scale * (radial * std::sin(a) + angular * std::cos(a))};
      }
  };

  void Disk::run(Real dt, Real end, Real speed) const
  {
    if (!(dt > 0 && end > 0 && speed >= 0))
      Alert::Exception() << "Invalid step, duration or amplitude." << Alert::Raise;
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    auto mesh = initial();
    VectorP1<Mesh<Context::Local>> V(mesh, 2);
    MMG::VectorGridFunction X(V), u(V);
    X = VectorFunction(2, [](const Point& x) { return x.getPhysicalCoordinates(); });
    u = VectorFunction(2, [&](const Point& x) { return excitation(x, speed); });
    const Fluid gas = m_name == "spin" ? Fluid{1.e-6, 0} : Fluid{1.2, 1.8e-5};
    const Flow flow{{1, 0.001}, gas, 0, 0, false};
    const Real G = m_benchmark ? 1 : 12300;
    // Unilateral wall stiffness in Pa/m, scaled to the radial spacing.
    Optional<Real> stiffness;
    if (m_impact)
      stiffness = 100 * G * m_n / m_radius;
    const Rubber body{m_benchmark ? flow.water : Fluid{937, 0}, G, X, stiffness,
      m_name == "euler" ? 1. : 0.5, m_penalty};
    const auto map = Jacobian(X);

    const auto I = Math::SpatialMatrix<Real>::Identity(2, 2);
    std::ofstream out("history.csv");
    out << std::setprecision(16)
        << "step,time,vertices,cells,area,mass,px,py,angular,mode,stress,stretch,"
           "jmin,jmax,min_det,gap,kinetic,fluid,elastic,contact,viscous,pressure,"
           "streamline,contact_work,iterations,fluid_pressure,transport,dilation,outflow,"
           "air_y,umax,bulk,time_loss,wall\n";
    Real timeLoss = 0, viscous = 0, pressure = 0, streamline = 0, work = 0;
    Real fluidPressure = 0, transport = 0, dilation = 0, outflow = 0;
    Flow::Step result{};
    size_t frame = 0;
    constexpr size_t frames = 24;
    for (size_t k = 0;; ++k)
    {
      const Real time = std::min(end, k * dt);
      if (k)
      {
        result = flow.advance(mesh, u, time - (k - 1) * dt, &body);
        viscous += result.viscous;
        timeLoss += result.timeLoss;
        pressure += result.pressureWork;
        streamline += result.streamline;
        work += result.contactWork;
        fluidPressure += result.fluidPressure;
        transport += result.transport;
        dilation += result.dilation;
        outflow += result.outflow;
      }
      Real mass = 0, px = 0, py = 0, angular = 0, mode = 0, stress = 0;
      Real stretch = 0, jmin = std::numeric_limits<Real>::max(), jmax = 0;
      Real gap = jmin, minimum = jmin, kinetic = 0, fluid = 0, elastic = 0;
      Real airY = jmin, maximum = 0, bulk = 0;
      for (auto c = mesh.getCell(); c; ++c)
      {
        const auto& rule = QF::QuadratureFormula::get(2, c->getGeometry());
        const auto& points = c->getQuadrature(rule);
        const Point& center = points.getPoint(0);
        const Real det = center.getJacobian().determinant();
        if (!(det > 0))
          Alert::Exception() << "Inverted triangle " << c->getIndex() << Alert::Raise;
        minimum = std::min(minimum, det);
        const bool solid = c->getAttribute() == Solid;
        Real density = 0;
        if (solid)
        {
          const auto F = map(center).inverse();
          const Real J = F.determinant(), trace = F.squaredNorm();
          density = body.material.density / J;
          jmin = std::min(jmin, J);
          jmax = std::max(jmax, J);
          const Real root = std::sqrt(std::max(Real(0), trace * trace - 4 * J * J));
          stretch = std::max(stretch, std::sqrt((trace + root) / 2));
          stress = std::max(stress, G * (F * F.transpose() - I).norm());
          elastic += G * c->getMeasure() * (trace - 2 * J) / (2 * J);
          bulk += body.bulk() * c->getMeasure() * (J - 1) * (J - 1) / (2 * J);
          for (Index i : c->getVertices())
            gap = std::min(gap, mesh.getVertexCoordinates(i).y());
        }
        else
        {
          density = flow.fluid(c->getAttribute().value()).density;
          for (Index i : c->getVertices())
            airY = std::min(airY, mesh.getVertexCoordinates(i).y());
        }
        for (size_t i = 0; i < points.getSize(); ++i)
        {
          const auto& x = points.getPoint(i);
          const auto value = u(x);
          maximum = std::max(maximum, value.norm());
          const Real w = density * rule.getWeight(i) * x.getDistortion();
          if (!solid)
          {
            fluid += w * value.squaredNorm() / 2;
            continue;
          }
          mass += w;
          px += w * value.x();
          py += w * value.y();
          angular += w * (x.x() * value.y() - x.y() * value.x());
          kinetic += w * value.squaredNorm() / 2;
          const auto r = X(x) - m_center;
          const auto displacement = x.getPhysicalCoordinates() - X(x);
          mode += w * (r.x() * displacement.x() - r.y() * displacement.y());
        }
      }
      if (m_impact && airY <= 0)
        Alert::Exception() << "Air reached the wall." << Alert::Raise;
      if (!(jmin > 0 && std::isfinite(kinetic + elastic + fluid)))
        Alert::Exception() << "Invalid state." << Alert::Raise;
      const bool done = end - time <= 64 * std::numeric_limits<Real>::epsilon() * end;
      if (frame * end <= frames * time || done)
      {
        mesh.save("step-" + std::to_string(k) + ".mesh", IO::FileFormat::MEDIT);
        ++frame;
      }
      const Real wall = std::chrono::duration<Real>(Clock::now() - start).count();
      out << k << ',' << time << ',' << mesh.getVertexCount() << ','
          << mesh.getCellCount() << ',' << mesh.getArea(Solid) << ',' << mass << ',' << px
          << ',' << py << ',' << angular << ',' << mode / (mass * m_radius * m_radius)
          << ',' << stress << ',' << stretch << ',' << jmin << ',' << jmax << ','
          << minimum << ',' << gap << ',' << kinetic << ',' << fluid << ',' << elastic
          << ',' << result.contactEnergy << ',' << viscous << ',' << pressure << ','
          << streamline << ',' << work << ',' << result.iterations << ',' << fluidPressure
          << ',' << transport << ',' << dilation << ',' << outflow << ','
          << (airY == std::numeric_limits<Real>::max() ? 0 : airY) << ',' << maximum
          << ',' << bulk << ',' << timeLoss << ',' << wall << std::endl;
      if (!out)
        Alert::Exception() << "Cannot write history." << Alert::Raise;
      if (done)
        break;
    }
  }
}

int main(int argc, char** argv)
{
  if (argc < 7)
  {
    std::cerr << "Expected case n dt end excitation areaPenalty and PETSc options.\n";
    return EXIT_FAILURE;
  }
  auto ierr = PetscInitialize(&argc, &argv, nullptr, nullptr);
  assert(ierr == PETSC_SUCCESS);
  int result = EXIT_SUCCESS;
  try
  {
    FreeSurface::Disk(argv[1], std::stoul(argv[2]), std::stod(argv[6]))
      .run(std::stod(argv[3]), std::stod(argv[4]), std::stod(argv[5]));
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    result = EXIT_FAILURE;
  }
  ierr = PetscFinalize();
  assert(ierr == PETSC_SUCCESS);
  return result;
}
