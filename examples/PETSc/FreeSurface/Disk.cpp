/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/Disk.cpp
 * @brief A material disk with a fitted, optionally vented fluid exterior.
 *
 * Arguments are case, radial divisions, time step, end time, excitation
 * (tip, translation, angular or impact speed) and outer radius in disk radii
 * for tow (zero otherwise). Append -slip to the case for tangential slip.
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
       * @param name One of mode, spin, triple, zhao, wall, cap, dry or tow, with optional -slip.
       * @param n Number of radial intervals in the solid.
       * @param outer Exterior radius in units of the disk radius for tow.
       */
      Disk(StringView name, size_t n, Real outer)
        : m_name(name.substr(0, name.find('-'))),
          m_n(n),
          m_outer(outer),
          m_slip(name.ends_with("-slip")),
          m_tow(m_name == "tow"),
          m_benchmark(m_name == "zhao"),
          m_impact(m_name == "wall" || m_name == "cap" || m_name == "dry"),
          m_radius(m_benchmark ? 0.2 : 0.0262),
          m_center(m_benchmark ? SpatialPoint{0.5, 0.5}
                               : SpatialPoint{0, m_impact ? 1.05 * m_radius : 0})
      {
        if (n < 2 || (m_impact && n % 2) || (m_tow ? outer <= 1 : outer != 0) ||
          name.size() != m_name.size() + (m_slip ? 5 : 0) ||
          !(m_benchmark || m_impact || m_name == "mode" || m_tow || m_name == "spin" ||
            m_name == "triple"))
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
      Real m_outer;
      bool m_slip, m_tow;
      bool m_benchmark, m_impact;
      Real m_radius;
      SpatialPoint m_center;

      /// @returns Fitted positively oriented triangles with cell and face labels.
      MMG::Mesh initial() const
      {
        const size_t n = m_n, count = 8 * n;
        const size_t layers = m_tow ? std::ceil(n * std::log(m_outer) * 4 / pi)
          : m_benchmark             ? 2 * n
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
            const Real r = m_tow ? m_radius * std::pow(m_outer, Real(k) / layers)
                                 : m_radius + extent * k / layers;
            auto point = m_center + r * t;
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
        if (m_tow)
          return {0, 0};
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
    mesh.getConnectivity().compute(2, 1);
    VectorP1<Mesh<Context::Local>> V(mesh, 2);
    H1 S(std::integral_constant<size_t, 2>{}, mesh, 2);
    Quadratic position(S), velocity(S);
    MMG::VectorGridFunction X(V), u(V);
    const VectorFunction identity(
      2, [](const Point& x) { return x.getPhysicalCoordinates(); });
    const VectorFunction initialVelocity(
      2, [&](const Point& x) { return excitation(x, speed); });
    X = identity;
    position = identity;
    u = initialVelocity;
    velocity = initialVelocity;
    velocity.project(Region::Faces, u, Skin);
    const Fluid gas = m_tow ? Fluid{1000, 0}
      : m_name == "spin"    ? Fluid{1.e-6, 0}
                            : Fluid{1.2, 1.8e-5};
    const Flow flow{{1, 0.001}, gas, 0, 0, false};
    const Real G = m_benchmark ? 1 : 12300;
    // Unilateral wall stiffness in Pa/m, scaled to the radial spacing.
    Optional<Real> stiffness;
    if (m_impact)
      stiffness = 100 * G * m_n / m_radius;
    const Rubber body{m_benchmark ? flow.water : Fluid{937, 0}, G, X, stiffness, position,
      velocity, m_slip, m_tow ? Optional<Real>(speed) : std::nullopt};
    const auto map = Jacobian(X);
    const auto deformation = Jacobian(position);

    const auto I = Math::SpatialMatrix<Real>::Identity(2, 2);
    std::ofstream out("history.csv");
    out << std::setprecision(16)
        << "step,time,vertices,cells,area,mass,px,py,angular,mode,stress,stretch,"
           "jmin,jmax,min_det,gap,kinetic,fluid,elastic,contact,viscous,"
           "streamline,contact_work,iterations,fluid_pressure,transport,dilation,outflow,"
           "air_y,umax,drag,jump,normal,cell_error,j_rms,wall\n";
    Real viscous = 0, streamline = 0, work = 0;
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
      Real airY = jmin, maximum = 0, areaError = 0, variance = 0;
      for (auto c = mesh.getCell(); c; ++c)
      {
        const bool solid = c->getAttribute() == Solid;
        const auto& rule = QF::QuadratureFormula::get(solid ? 4 : 2, c->getGeometry());
        const auto& points = c->getQuadrature(rule);
        const Point center(*c, Polytope::Traits(c->getGeometry()).getCentroid());
        const Real det = center.getJacobian().determinant();
        if (!(det > 0))
          Alert::Exception() << "Inverted triangle " << c->getIndex() << Alert::Raise;
        minimum = std::min(minimum, det);
        Real density = 0;
        if (solid)
        {
          density = body.material.density * map(center).determinant();
          for (Index i : c->getVertices())
            gap = std::min(gap, mesh.getVertexCoordinates(i).y());
        }
        else
        {
          density = flow.fluid(c->getAttribute().value()).density;
          for (Index i : c->getVertices())
            airY = std::min(airY, mesh.getVertexCoordinates(i).y());
        }
        const auto average = solid ? deformation(center) * map(center).inverse() : I;
        Real cellArea = 0;
        for (size_t i = 0; i < points.getSize(); ++i)
        {
          const auto& x = points.getPoint(i);
          const auto value = solid ? velocity(x) : u(x);
          maximum = std::max(maximum, value.norm());
          const Real w = density * rule.getWeight(i) * x.getDistortion();
          if (!solid)
          {
            fluid += w * value.squaredNorm() / 2;
            continue;
          }
          const auto F = deformation(x) * map(x).inverse();
          const Real J = F.determinant(), trace = F.squaredNorm();
          jmin = std::min(jmin, J);
          jmax = std::max(jmax, J);
          const Real root = std::sqrt(std::max(Real(0), trace * trace - 4 * J * J));
          stretch = std::max(stretch, std::sqrt((trace + root) / 2));
          stress = std::max(stress, G * (F * F.transpose() - I).norm());
          elastic += G * w * (trace - 2 * J + 3 * (F - average).squaredNorm()) /
            (2 * body.material.density);
          variance += w * (J - 1) * (J - 1);
          cellArea += J * rule.getWeight(i) * x.getDistortion();
          mass += w;
          px += w * value.x();
          py += w * value.y();
          angular += w * (position(x).x() * value.y() - position(x).y() * value.x());
          kinetic += w * value.squaredNorm() / 2;
          const auto r = X(x) - m_center;
          const auto displacement = position(x) - X(x);
          mode += w * (r.x() * displacement.x() - r.y() * displacement.y());
        }
        if (solid)
          areaError = std::max(areaError, std::abs(cellArea / c->getMeasure() - 1));
      }
      if (m_impact && airY <= 0)
        Alert::Exception() << "Air reached the wall." << Alert::Raise;
      if (!(jmin > 0 && std::isfinite(kinetic + elastic + fluid)))
        Alert::Exception() << "Invalid state." << Alert::Raise;
      const bool done = end - time <= 64 * std::numeric_limits<Real>::epsilon() * end;
      if (m_tow && k == 1)
        u.save("impulse.sol", IO::FileFormat::MEDIT);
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
          << ',' << result.contactEnergy << ',' << viscous << ',' << streamline << ','
          << work << ',' << result.iterations << ',' << fluidPressure << ',' << transport
          << ',' << dilation << ',' << outflow << ','
          << (airY == std::numeric_limits<Real>::max() ? 0 : airY) << ',' << maximum
          << ',' << result.drag << ',' << result.jump << ',' << result.interfaceError
          << ',' << areaError << ',' << std::sqrt(variance / mass) << ',' << wall
          << std::endl;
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
    std::cerr << "Expected case n dt end excitation outerRadius and PETSc options.\n";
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
