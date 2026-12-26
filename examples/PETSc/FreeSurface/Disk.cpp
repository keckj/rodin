/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/Disk.cpp
 * @brief A material disk with a fitted, optionally vented fluid exterior.
 *
 * Arguments are case, radial divisions, time step, end time, excitation
 * and outer radius (pool half-width) in disk radii, zero for a closed exterior.
 * In pool cases the excitation is the unresolved film length in metres.
 * Use float or stiff for a preloaded equilibrium, cycle for withdrawal,
 * wagner for a prescribed plunge and entry or skip for a free soft disk.
 * For Greenhow and Lin use half-slip or neutral-slip with outer radius
 * 0.584 / 0.055 and elapsed time from 0.295 s.
 * Append -graded to wagner or skip to read initial.mesh in MEDIT format
 * with material cells and vertices first, tags Solid and Air, and n = R/h.
 * In other cases the excitation is a speed. The optional argument
 * mu=value sets the dynamic solid viscosity in Pa s for entry or skip (default
 * zero). For skip, U=value and beta=value set incident speed in m/s and
 * angle below horizontal in degrees (defaults 22 and 32). Use skip-track for
 * refinement along the skin and wake. The pool time step is an upper
 * bound on the strain-limited ALE step. Tracked shots save the mesh
 * at a fixed stride of at most 50 microseconds or every step if longer.
 * Append -force to float or stiff for periodic reconstruction and -slip
 * last for tangential slip. Each pool step writes a block to trace.csv with
 * edge label and endpoint x,y,p,u,v on the mesh before displacement.
 * Pool impacts use ambient traction. Append -air before -slip to resolve gas.
 * Use the same KSP options as FreeSurface.cpp.
 */
#include <chrono>
#include <fstream>
#include <iomanip>
#include <numbers>

#include <Rodin/PETSc.h>

#include "Pool.h"

namespace FreeSurface
{
  using namespace Geometry;
  using namespace Variational;
  using Math::SpatialPoint;
  constexpr Real pi = std::numbers::pi_v<Real>;

  /**
   * @param J Values of det F at the vertices and edge midpoints in cyclic order.
   * @returns Minimum over the triangle, including folds between quadrature points.
   */
  static Real minimumJacobian(const std::array<Real, 6>& J)
  {
    // J(r,s) = f + dr + es + ar² + brs + cs².
    const auto [f, g, h, p, q, t] = J;
    const Real a = 2 * (f + g - 2 * p), c = 2 * (f + h - 2 * t);
    const Real b = a + c - 2 * (g + h - 2 * q);
    const Real d = g - f - a, e = h - f - c;
    Real minimum = std::min({f, g, h});
    const auto edge = [&](Real A, Real B, Real C) {
      if (B < 0 && B + 2 * A > 0)
        minimum = std::min(minimum, C - B * B / (4 * A));
    };
    edge(a, d, f);
    edge(c, e, f);
    edge(a - b + c, b - 2 * c + d - e, h);
    const Real determinant = 4 * a * c - b * b;
    if (a > 0 && determinant > 0)
    {
      const Real r = (b * e - 2 * c * d) / determinant;
      const Real s = (b * d - 2 * a * e) / determinant;
      if (r > 0 && s > 0 && r + s < 1)
        minimum = std::min(minimum, f + (d * r + e * s) / 2);
    }
    return minimum;
  }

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
       * @param name Experiment with optional reconstruction and slip suffixes.
       * @param n Number of radial intervals in the solid.
       * @param outer Outer radius or pool half-width in units of the disk radius.
       */
      Disk(StringView name, size_t n, Real outer)
        : m_name(name.substr(0, name.find('-'))),
          m_n(n),
          m_outer(outer),
          m_slip(name.ends_with("-slip")),
          m_tow(m_name == "tow"),
          m_float(m_name == "float" || m_name == "stiff"),
          m_cylinder(m_name == "half" || m_name == "neutral"),
          m_pool(m_cylinder || m_float || m_name == "cycle" || m_name == "wagner" ||
            m_name == "entry" || m_name == "skip"),
          m_air(name.find("-air") != StringView::npos),
          m_forced(name.find("-force") != StringView::npos),
          m_graded(name.find("-graded") != StringView::npos),
          m_track(name.find("-track") != StringView::npos),
          m_benchmark(m_name == "zhao"),
          m_impact(m_name == "wall" || m_name == "cap" || m_name == "dry"),
          m_radius(m_cylinder ? 0.055
              : m_benchmark   ? 0.2
                              : 0.0262),
          m_center(m_benchmark ? SpatialPoint{0.5, 0.5}
                               : SpatialPoint{0, m_impact ? 1.05 * m_radius : 0})
      {
        if ((m_air && !m_pool) || (m_forced && !m_float) || n < 2 ||
          (m_impact && n % 2) || ((m_tow || m_pool) ? outer <= 1 : outer != 0) ||
          (m_graded && m_name != "wagner" && m_name != "skip") ||
          (m_track && m_name != "skip") ||
          name.size() != m_name.size() + (m_air ? 4 : 0) + (m_slip ? 5 : 0) +
              (m_forced ? 6 : 0) + (m_graded ? 7 : 0) + (m_track ? 6 : 0) ||
          !(m_pool || m_benchmark || m_impact || m_name == "mode" || m_tow ||
            m_name == "spin" || m_name == "triple"))
          Alert::Exception() << "Invalid disk experiment." << Alert::Raise;
      }

      /**
       * @param dt Requested step in seconds.
       * @param end End time in seconds.
       * @param speed Velocity scale, angular speed for spin or film thickness in a pool.
       * @param viscosity Dynamic viscosity of the soft disk in Pa s.
       * @param U Incident speed of the skipping disk in m/s.
       * @param beta Angle below horizontal in degrees.
       */
      void run(Real dt, Real end, Real speed, Real viscosity, Real U, Real beta) const;

    private:
      StringView m_name;
      size_t m_n;
      Real m_outer;
      bool m_slip, m_tow, m_float, m_cylinder, m_pool, m_air, m_forced;
      bool m_graded, m_track, m_benchmark, m_impact;
      Real m_radius;
      SpatialPoint m_center;

      /// @returns Fitted positively oriented triangles with cell and face labels.
      MMG::Mesh initial() const
      {
        if (m_graded)
        {
          MMG::Mesh mesh;
          mesh.load("initial.mesh", IO::FileFormat::MEDIT);
          mesh.getConnectivity().compute(1, 2);
          mesh.getConnectivity().compute(0, 2);
          return mesh;
        }
        const size_t n = m_n, count = 8 * n;
        const size_t layers = m_pool
          ? std::ceil(std::log(1 + (m_outer - 1) * n / 3) / std::log(4. / 3))
          : m_tow       ? std::ceil(n * std::log(m_outer) * 4 / pi)
          : m_benchmark ? 2 * n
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
            if (m_pool)
            {
              const Real side = m_outer / std::max(std::abs(t.x()), std::abs(t.y()));
              const Real ratio = std::pow(1 + (side - 1) * n / 3, Real(k) / layers);
              point = (m_radius * (1 + 3 * (ratio - 1) / n)) * t;
              if (m_cylinder)
              {
                // In the initial center frame, map the outer square to the tank.
                const Real y = point.y() > 0 ? 0.902 - 0.369592375 : 0.369592375;
                const Real fraction = 3 * (ratio - 1) / (n * (side - 1));
                point[1] *= 1 + fraction * (y / (m_radius * m_outer) - 1);
              }
            }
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

  void Disk::run(Real dt, Real end, Real speed, Real viscosity, Real U, Real beta) const
  {
    if (!(dt > 0 && end > 0 && speed >= 0 && viscosity >= 0 &&
          std::isfinite(viscosity) && U > 0 && std::isfinite(U) && beta > 0 && beta <= 90) ||
      (viscosity && m_name != "skip" && m_name != "entry"))
    {
      Alert::Exception() << "Invalid step, duration, amplitude, viscosity or incidence."
                         << Alert::Raise;
    }
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    auto cells = initial();
    cells.getConnectivity().compute(2, 1);
    const bool cycle = m_name == "cycle", wagner = m_name == "wagner";
    const bool shot = m_name == "skip";
    const Real film = m_pool ? speed : 0;
    const Real gap0 = m_cylinder ? 0.014592375 : cycle ? 0.004 : (wagner ? 0 : 0.002);
    // Give the inscribed polygon the exact circular mass per unit span.
    const Real solidDensity = m_cylinder
      ? (m_name == "half" ? 500 : 1000) * pi * m_radius * m_radius / cells.getArea(Solid)
      : 937;
    std::unique_ptr<Pool> pool;
    if (m_pool)
    {
      pool = std::make_unique<Pool>(
        std::move(cells), m_radius / m_n, film, -m_radius - gap0, m_float,
        !m_float && !m_air, m_track);
    }
    auto state =
      pool ? pool->fit(nullptr, 0, false) : std::make_unique<DiskState>(std::move(cells));
    const VectorFunction identity(
      2, [](const Point& x) { return x.getPhysicalCoordinates(); });
    const VectorFunction initialVelocity(
      2, [&](const Point& x) { return excitation(x, speed); });
    state->reference = identity;
    state->position = identity;
    if (pool)
    {
      const Real angle = beta * pi / 180;
      const SpatialPoint incident = shot
        ? SpatialPoint{U * std::cos(angle), -U * std::sin(angle)}
        : SpatialPoint{0,
            m_cylinder           ? -2.89395
              : m_float || cycle ? 0.
                                 : -5.};
      state->material = VectorFunction(2, [&](const Point&) { return incident; });
    }
    else
    {
      state->velocity = initialVelocity;
      state->material = initialVelocity;
      state->material.project(Region::Faces, state->velocity, Skin);
    }
    const Fluid gas = m_pool && !m_float && !m_air ? Fluid{0, 0}
      : m_tow                                      ? Fluid{1000, 0}
      : m_name == "spin"                           ? Fluid{1.e-6, 0}
                                                   : Fluid{1.2, 1.8e-5};
    const Flow flow = pool ? Flow{{1000, 0.001}, gas, 9.81, 0.072, false}
                           : Flow{{1, 0.001}, gas, 0, 0, false};
    const Reconstruction reconstruction{flow, m_radius / m_n, film};
    const Real G = m_benchmark ? 1 : (m_name == "stiff" || wagner ? 12.3e6 : 12300);
    Optional<Real> stiffness;
    if (m_impact)
      stiffness = 100 * G * m_n / m_radius;
    Optional<std::array<Real, 2>> preload;
    if (m_float)
      preload = std::array<Real, 2>{pool->height, m_outer * m_radius};
    const auto I = Math::SpatialMatrix<Real>::Identity(2, 2);
    std::ofstream nodes, events, trace;
    if (pool)
    {
      trace.exceptions(std::ios::badbit | std::ios::failbit);
      trace.open("trace.csv");
      trace << std::setprecision(17);
      nodes.open("material.bin", std::ios::binary);
      events.open("events.csv");
      events << std::setprecision(17)
             << "step,time,before,after,px,py,dpx,dpy,K,P,S,dK,dP,dS,arc,gap,shift,adapt,"
                "Ix,Iy,remapIx,remapIy,rawK,rawPx,rawPy,scale,wallX,wallY,capX,capY,"
                "convX,convY,sweepX,sweepY,retries\n";
    }
    std::ofstream out("history.csv");
    out << std::setprecision(16)
        << "step,time,vertices,cells,area,mass,px,py,angular,mode,stress,stretch,"
           "jmin,jmax,min_det,gap,kinetic,fluid,elastic,contact,viscous,"
           "streamline,contact_work,iterations,fluid_pressure,transport,dilation,outflow,"
           "air_y,umax,drag,jump,normal,cell_error,j_rms,wall";
    if (pool)
    {
      out << ",water,wet,cx,cy,level,depth,film_gap,fp_x,fp_y,gravity,surface,transient,"
             "energy,lift,impulse,remap,immersed,water_speed,air_speed,gravity_work,"
             "tension_work";
    }
    out << '\n';
    Real viscous = 0, streamline = 0, work = 0;
    Real fluidPressure = 0, transport = 0, dilation = 0, outflow = 0;
    Flow::Step result{};
    size_t frame = 0;
    const size_t frames = shot ? 300 : (pool ? 48 : 24);
    const size_t stride = std::max<size_t>(1, static_cast<size_t>(50.e-6 / dt));
    Real gravityWork = 0, tensionWork = 0;
    Real transient = 0, impulse = 0, remap = 0, lastX = 0, lastY = 0;
    Real time = 0;
    for (size_t k = 0;; ++k)
    {
      const Real next = std::min(end, pool && k ? time + dt : k * dt);
      Real delta = next - time;
      Optional<Real> tow;
      if (m_tow)
        tow = speed;
      if (wagner || cycle)
        tow = wagner ? -5. : (next <= end * 0.4 ? -0.25 : 0.25);
      const auto bodyOf = [&]() {
        return Rubber{m_benchmark ? flow.water : Fluid{solidDensity, viscosity}, G,
          state->reference, stiffness, state->position, state->material, m_slip, tow,
          preload, m_cylinder || wagner, pool ? &pool->cuts : nullptr,
          pool ? &trace : nullptr, m_radius / m_n};
      };
      Balance before, raw;
      size_t retries = 0;
      Real water = 0;
      const bool reconstruct = k && pool && (!m_float || (m_forced && k % 10 == 0));
      if (k)
      {
        const auto body = bodyOf();
        do
        {
          result = flow.advance(state->mesh, state->velocity, delta, &body);
          if (result.retry && !(result.dt < delta && time + result.dt > time))
            Alert::Exception() << "Unresolved mesh motion." << Alert::Raise;
          retries += result.retry;
          delta = result.dt;
        } while (result.retry);
        time = delta == next - time ? next : time + delta;
        transient += result.transient;
        gravityWork += result.gravityWork;
        tensionWork += result.tensionWork;
        impulse += result.lift * delta;
        if (reconstruct)
        {
          before = reconstruction.measure(*state);
          water = state->mesh.getArea(Water);
          auto old = std::move(state);
          state = pool->fit(old.get(), delta, m_forced);
          raw = reconstruction.measure(*state);
          if (!m_float)
          {
            auto budget = before;
            budget.potential = raw.potential;
            budget.length = raw.length;
            budget.kinetic -= std::max(0., result.dilation - result.transport);
            if (!reconstruction.project(*old, old->mesh, *state, budget))
              Alert::Exception() << "Infeasible transfer budget." << Alert::Raise;
          }
        }
        viscous += result.viscous;
        streamline += result.streamline;
        work += result.contactWork;
        fluidPressure += result.fluidPressure;
        transport += result.transport;
        dilation += result.dilation;
        outflow += result.outflow;
      }
      auto& mesh = state->mesh;
      auto& position = state->position;
      auto& velocity = state->material;
      auto& X = state->reference;
      auto& u = state->velocity;
      const auto body = bodyOf();
      const auto map = Jacobian(X);
      const auto deformation = Jacobian(position);
      Real cx = 0, cy = 0, immersed = 0, waterSpeed = 0, airSpeed = 0;
      std::vector<Real> colors;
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
          if (pool)
          {
            std::array<Real, 6> J;
            size_t j = 0;
            for (const auto& a :
              {SpatialPoint{0, 0}, SpatialPoint{1, 0}, SpatialPoint{0, 1},
                SpatialPoint{0.5, 0}, SpatialPoint{0.5, 0.5}, SpatialPoint{0, 0.5}})
            {
              const Point point(*c, a);
              J[j++] = deformation(point).determinant() / map(center).determinant();
              const auto v = position(point);
              for (Real d : {v.x(), v.y()})
                nodes.write(reinterpret_cast<const char*>(&d), sizeof(d));
            }
            const Real bound = minimumJacobian(J);
            if (!(bound > 0))
            {
              Alert::Exception() << "Fold in cell " << c->getIndex() << " at " << time
                                 << " s, minimum J = " << bound << Alert::Raise;
            }
            jmin = std::min(jmin, bound);
          }
          density = body.material.density * map(center).determinant();
          for (Index i : c->getVertices())
            gap = std::min(gap, mesh.getVertexCoordinates(i).y());
        }
        else
        {
          density = flow.fluid(c->getAttribute().value()).density;
          for (Index i : c->getVertices())
          {
            airY = std::min(airY, mesh.getVertexCoordinates(i).y());
            if (pool)
            {
              const auto& d = state->space.getDOFs(0, i);
              Real& peak = c->getAttribute() == Water ? waterSpeed : airSpeed;
              peak = std::max(peak, std::hypot(u[d[0]], u[d[1]]));
            }
          }
        }
        const auto average = solid ? deformation(center) * map(center).inverse() : I;
        Real cellArea = 0, peak = 0;
        if (pool && solid)
        {
          const auto& v = c->getVertices();
          const auto d = [&](Index i) {
            return mesh.getVertexCoordinates(i).y() - pool->height;
          };
          immersed += c->getMeasure() * fraction({d(v[0]), d(v[1]), d(v[2])});
        }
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
          peak = std::max(peak, std::sqrt((trace + root) / 2));
          stretch = std::max(stretch, peak);
          cx += w * position(x).x();
          cy += w * position(x).y();
          stress = std::max(stress, G * (F * F.transpose() - I).norm());
          elastic += G * w *
            (trace - 2 * J + (Rubber::variance - 1) * (F - average).squaredNorm()) /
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
        if (pool)
          colors.push_back(peak);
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
      if (done || (m_track ? k % stride == 0 : frame * end <= frames * time))
      {
        if (!pool)
          mesh.save("step-" + std::to_string(k) + ".mesh", IO::FileFormat::MEDIT);
        if (pool)
        {
          std::ofstream data("step-" + std::to_string(k) + ".dat");
          data << std::setprecision(17);
          for (auto v = mesh.getVertex(); v; ++v)
            data << v->getCoordinates().x() << ' ' << v->getCoordinates().y() << '\n';
          for (auto c = mesh.getCell(); c; ++c)
          {
            const auto& ids = c->getVertices();
            data << ids[0] << ' ' << ids[1] << ' ' << ids[2] << ' '
                 << c->getAttribute().value() << ' ' << colors[c->getIndex()] << '\n';
          }
        }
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
          << ',' << areaError << ',' << std::sqrt(variance / mass) << ',' << wall;
      if (pool)
      {
        const auto b = reconstruction.measure(*state);
        const Real gravity = b.potential + flow.gravity * cy;
        const Real surface = flow.tension * b.length;
        const Real energy = kinetic + elastic + fluid + gravity + surface;
        if (reconstruct)
        {
          const auto dp = b.momentum - before.momentum;
          const Real dk = b.kinetic - before.kinetic, dg = b.potential - before.potential;
          const Real ds = flow.tension * (b.length - before.length);
          remap += dk + dg + ds;
          events << k << ',' << time << ',' << water << ',' << mesh.getArea(Water) << ','
                 << before.momentum.x() << ',' << before.momentum.y() << ',' << dp.x()
                 << ',' << dp.y() << ',' << before.kinetic << ',' << before.potential
                 << ',' << flow.tension * before.length << ',' << dk << ',' << dg << ','
                 << ds << ',' << pool->wet << ',' << pool->minGap << ','
                 << pool->correction << ',' << pool->adaptations << ','
                 << (tow ? delta * result.drag : px - lastX) << ','
                 << (tow ? delta * result.lift : py - lastY + delta * flow.gravity * mass)
                 << ",0,0," << raw.kinetic << ',' << raw.momentum.x() << ','
                 << raw.momentum.y() << ',' << state->scale;
          for (const auto& value :
            {result.wall, result.capillary, result.convection, result.sweep})
            events << ',' << value.x() << ',' << value.y();
          events << ',' << retries << std::endl;
        }
        lastX = px;
        lastY = py;
        out << ',' << mesh.getArea(Water) << ',' << pool->wet << ',' << cx / mass << ','
            << cy / mass << ',' << pool->height << ',' << pool->depth << ','
            << pool->minGap << ',' << b.momentum.x() << ',' << b.momentum.y() << ','
            << gravity << ',' << surface << ',' << transient << ',' << energy << ','
            << result.lift << ',' << impulse << ',' << remap << ',' << immersed << ','
            << waterSpeed << ',' << airSpeed << ',' << gravityWork << ',' << tensionWork;
      }
      out << std::endl;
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
    std::cerr
      << "Expected case n dt end excitation outerRadius [mu=...] [U=...] [beta=...] "
         "and PETSc options.\n";
    return EXIT_FAILURE;
  }
  auto ierr = PetscInitialize(&argc, &argv, nullptr, nullptr);
  assert(ierr == PETSC_SUCCESS);
  int result = EXIT_SUCCESS;
  try
  {
    Rodin::Real viscosity = 0, U = 22, beta = 32;
    const bool shot = Rodin::StringView(argv[1]).starts_with("skip");
    for (int i = 7; i < argc && argv[i][0] != '-'; ++i)
    {
      const std::string option(argv[i]);
      const auto split = option.find('=');
      if (split == std::string::npos)
        Rodin::Alert::Exception() << "Expected key=value." << Rodin::Alert::Raise;
      const auto key = option.substr(0, split);
      const auto value = option.substr(split + 1);
      size_t count = 0;
      if (key == "mu")
        viscosity = std::stod(value, &count);
      else if (shot && key == "U")
        U = std::stod(value, &count);
      else if (shot && key == "beta")
        beta = std::stod(value, &count);
      if (!count || count != value.size())
        Rodin::Alert::Exception() << "Invalid disk option " << option << Rodin::Alert::Raise;
    }
    FreeSurface::Disk(argv[1], std::stoul(argv[2]), std::stod(argv[6]))
      .run(std::stod(argv[3]), std::stod(argv[4]), std::stod(argv[5]), viscosity, U, beta);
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
