/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/Entry.cpp
 * @brief A half ball at a fitted water surface with ambient pressure.
 *
 * Arguments are half-ball mesh, case (cavity, plunge, oblique, incline, faceted, rigid, skim, skip), water pitch
 * in radii, step and duration in microseconds, speed in m/s, grid seed
 * and initial gap in mm, viscosity in Pa s and solid step limit in microseconds.
 * Optional arguments are the off-centring (-1 for donor, minmod or recovered for limiting), rounding
 * multiplier (or tangent for volume-neutral linearized smoothing), switch for the bounded vertical moment correction, initial backspin
 * in rad/s for skip (default zero, positive about the negative y axis) and
 * incidence below horizontal in degrees (default 32, or 10 for skim),
 * and suction for skip or faceted (off, probe, sealed or bound).
 * In compression-only skip runs append cf or ratio and its coefficient
 * for a split tangential impulse on loaded faces.
 * Alternatively append cloth (g/m²), pickup (kg/m²), knit (N/m),
 * bulge (signed mm) or bridge (mm) and one value for an isolated P1 test.
 * Probe discards the wet trial and advances the original unilateral solution.
 * For a quadratic solid append q2 and the .hex path after off.
 * Append G and a positive shear multiplier to a free skip, with or without
 * q2. This scales only the elastic potential, including its volume penalty.
 * Append bisect last to halve rejected solid intervals as in PETSc_Ball.
 * Fractional step limits are rounded to the nearest nanosecond.
 */
#include "Ball.h"
#include "Impact.h"
#include "Traction.h"

namespace FreeSurface
{
  /**
   * @brief Slip coupling on an intact material triangulation.
   *
   * ## Architecture
   *
   * Recompute the midpoint material trajectory at each trial normal load.
   * Check its moving skin against the independently advected water faces.
   */
  class Entry
  {
    public:
      /**
       * Run @p ball in @p mode with spacing @p h, maximum steps @p dt and @p substep until @p duration in nanoseconds, speed @p speed, seed @p seed and gap @p gap.
       * Use @p flux for the midpoint donor fraction (negative for explicit donor),
       * @p minmod for the slope limiter, @p rounding for crest relaxation and @p height for vertical moment control.
       * Use @p recovered for dissipation on unresolved velocity jumps.
       * Use @p tangentCrest to remove normal displacement from crest relaxation.
       * Set @p backspin in rad/s about the negative y axis for elastic entry.
       * Measure @p incidence in degrees down from the horizontal.
       * Enable @p bisect for recovery from a rejected material substep.
       * Use @p suction for opening contacts on the triangulated skin.
       * Use @p cover for one optional change to the free P1 shot.
       */
      static void run(Ball& ball, StringView mode, Real h, Index dt, Index duration,
        Real speed, Index seed, Real gap, Index substep, Real flux, bool minmod,
        bool recovered, Real rounding, bool tangentCrest, bool height, Real backspin,
        Real incidence, Suction suction, Traction traction, bool bisect,
        Optional<Cover> cover)
      {
        const auto begin = std::chrono::steady_clock::now();
        const Real angle = incidence * std::numbers::pi_v<Real> / 180;
        constexpr Real energy = shear * radius * radius * radius;
        const Real momentum = energy / wave;
        const bool faceted = mode == "faceted";
        const bool prescribed = mode == "oblique" || mode == "incline" || faceted;
        const bool fixed = mode == "plunge" || prescribed,
                   rigid = mode == "rigid" || mode == "skim";
        const bool tank = rigid || mode == "skip" || mode == "incline";
        const bool shot = tank || prescribed, cavity = mode == "cavity";
        if (!shot && !fixed && !cavity)
          Alert::Exception() << "Unknown entry mode." << Alert::Raise;
        ball.m_cover = std::move(cover);
        auto& cloth = ball.m_cover;
        if (cloth && cloth->slope())
          gap -= 1 + ball.m_X.row(2).minCoeff();
        Field X = ball.m_X;
        X.row(2).array() += 1 + gap;
        const auto& m = ball.m_mass;
        Real mass = m.sum();
        const Real reference = ball.m_X.colwise().squaredNorm().dot(m) / 3;
        Vec loadImpulse = Vec::Zero();
        Field V = Field::Zero(3, X.cols());
        V.row(2).setConstant(-speed * (shot ? std::sin(angle) : 1) / wave);
        if (shot)
          V.row(0).setConstant(speed * std::cos(angle) / wave);
        if (backspin != 0)
        {
          if (mode != "skip" || !std::isfinite(backspin))
          {
            Alert::Exception() << "Expected finite initial backspin for skip."
                               << Alert::Raise;
          }
          const Vec centre = X * m / mass;
          const Vec omega = -backspin * radius / wave * Vec::UnitY();
          for (Index i = 0; i < X.cols(); ++i)
            V.col(i) += omega.cross(Vec(X.col(i) - centre));
        }
        Body body;
        for (const auto& K : ball.m_cells)
          body.cells.push_back(K.nodes);
        for (Tri t : ball.m_faces)
        {
          const Vec a = ball.m_X.col(t[0]), b = ball.m_X.col(t[1]),
                    c = ball.m_X.col(t[2]);
          if (a.dot((b - a).cross(c - a)) < 0)
            std::swap(t[1], t[2]);
          body.skin.push_back(t);
        }
        std::ofstream covering;
        if (cloth)
        {
          cloth->prepare(ball.m_X, body.skin, ball.m_mass, ball.m_inverse);
          mass = m.sum();
          covering.open("cover.csv");
          covering << "step,coreX,coreZ,coreVx,coreVz,addedKg,reserveKg,energyJ,captureJ\n"
                   << std::setprecision(16);
        }
        if (cavity)
        {
          body = {};
          X.resize(3, 0);
          V.resize(3, 0);
        }
        else
          checkSkin(body, X);
        const Vec low = tank ? Vec(-8, 0, -10)
          : cavity           ? Vec(0, 0, -4.8)
                             : Vec(-3, 0, -3);
        const Vec high = tank ? Vec(24, 10, 18)
          : cavity            ? Vec(3.6, 3.6, 2.4)
                              : Vec(prescribed ? 4 : 3, 3, 3);
        Basin pool(h, low, high, seed, cavity);
        if (cloth && cloth->bridge())
        {
          pool.bridge = cloth->bridge();
          suction = Suction::Bound;
        }
        if (flux >= 0)
          pool.flux = flux;
        pool.minmod = minmod;
        pool.recovered = recovered;
        pool.rounding = rounding;
        pool.tangentCrest = tangentCrest;
        pool.height = height;
        if (mode == "skip" || faceted)
          pool.solid = &body;
        if (suction != Suction::Off && !pool.solid)
          Alert::Exception() << "Suction requires a triangulated skin." << Alert::Raise;
        if (fixed)
          pool.g = 0;
        const Vec origin = pool.moment();
        const auto spin = [&]() {
          Real value = pool.angular();
          for (Index i = 0; i < X.cols(); ++i)
            value += m[i] * (X(2, i) * V(0, i) - X(0, i) * V(2, i));
          return value;
        };
        Real angular = spin();
        Vec integral = Vec::Zero(), impulse = Vec::Zero();
        Vec total = pool.velocity * pool.mass;
        if (!cavity)
          total += V * m;
        std::ofstream out("history.csv");
        out << "step,time,x,z,vx,vz,bottom,wet,depth,volume,det,umax,fluid,ix,iz,"
               "mx,my,mz,tx,ty,tz,angular,torque,px,pz,transfer,work,slip,defect,"
               "penetration,shift,wall,jmin,solid,self,loss,swept,qmin,fits,coverage,"
               "repair,attack,ballmass,stretch,tilt,backspin"
            << std::endl
            << std::setprecision(16);
        Real transfer = 0, work = 0, slip = 0, loss = 0, capture = 0;
        std::ofstream peak("peak.csv");
        peak << "step,i,local,x,y,z,u,v,w,m,dx,dz,boundary\n" << std::setprecision(16);
        Index time = 0;
        // Keep the prescribed 1.5 ms comparison on a uniform time grid.
        const Index cadence = prescribed ? 1500000 : 1000000;
        for (Index step = 0;; ++step)
        {
          Vec centre = Vec::Zero(), mean = Vec::Zero(),
              dp = pool.velocity * pool.mass - total;
          Real jmin = 1, solid = 0;
          if (!cavity)
          {
            centre = X * m / mass;
            mean = V * m / mass;
            dp += V * m;
            solid = V.colwise().squaredNorm().dot(m) / 2;
            ball.integrate([&](const auto& K) {
              const Tensor F = K.deformation(X);
              const Real J = F.determinant();
              if (!(J > 0))
                Alert::Exception() << "Invalid solid endpoint." << Alert::Raise;
              jmin = std::min(jmin, J);
              solid += ball.m_scale * K.volume *
                ((F.squaredNorm() - 3) / 2 - std::log(J) +
                  ball.m_bulk * (J - 1) * (J - 1) * (1 + 1 / J) / 4);
              return true;
            });
          }
          Real attack = 0, stretch = 0, rotation = 0;
          if (!cavity)
          {
            // Angular momentum about the centre divided by current inertia.
            // This includes contributions from deformational velocity.
            for (Index i = 0; i < X.cols(); ++i)
              rotation -= m[i] * Vec(X.col(i) - centre).cross(Vec(V.col(i) - mean)).y();
            // Reflect the second moment in the symmetry plane, as in Ball.
            Vec origin = centre;
            origin.y() = 0;
            const Field D = X.colwise() - origin;
            Tensor C = D * m.asDiagonal() * D.transpose();
            C(0, 1) = C(1, 0) = C(1, 2) = C(2, 1) = 0;
            const Vec axes =
              Eigen::SelfAdjointEigenSolver<Tensor>(C, Eigen::EigenvaluesOnly)
                .eigenvalues();
            stretch = std::pow(axes[2] * axes[1], 0.25) / std::sqrt(reference);
            rotation *= wave / (radius * (C(0, 0) + C(2, 2)));
            attack =
              std::atan2(2 * C(0, 2), C(0, 0) - C(2, 2)) * 90 / std::numbers::pi_v<Real>;
          }
          // Record the complete one-ring around the fastest water vertex.
          Eigen::Index vertex;
          const Real fastest = pool.velocity.colwise().norm().maxCoeff(&vertex);
          const Index top = vertex;
          IndexSet star;
          for (const auto& t : pool.wet)
          {
            if (std::ranges::find(t, top) != t.end())
              star.insert(t.begin(), t.end());
          }
          for (Index i : star)
          {
            const Vec mm = pool.x[i] * (1000 * radius);
            const Vec v = pool.velocity.col(i) * wave;
            peak << step << ',' << i << ',' << (i == top) << ',' << mm.x() << ','
                 << mm.y() << ',' << mm.z() << ',' << v.x() << ',' << v.y() << ','
                 << v.z() << ',' << pool.mass[i] * density * radius * radius * radius
                 << ',' << mm.x() - centre.x() * 1000 * radius << ','
                 << mm.z() - centre.z() * 1000 * radius << ',' << pool.mobile.count(i)
                 << '\n';
          }
          const Vec dm = pool.moment() - origin;
          const Real volume = radius * radius * radius;
          const Real first = density * volume * radius;
          if (cloth)
          {
            const auto& core = cloth->core();
            const Vec position = X * core / core.sum();
            const Vec velocity = V * core / core.sum();
            solid += ball.m_coverEnergy;
            covering << step << ',' << position.x() * radius << ','
                     << position.z() * radius << ',' << velocity.x() * wave << ','
                     << velocity.z() * wave << ',' << (mass - core.sum()) * density * volume
                     << ',' << cloth->remaining() * density * volume << ','
                     << ball.m_coverEnergy * energy << ',' << capture * energy << std::endl;
            if (!covering)
              Alert::Exception() << "Cannot write cover history." << Alert::Raise;
          }
          out << step << ',' << time * 1.e-9 << ',' << centre.x() * radius << ','
              << centre.z() * radius << ',' << mean.x() * wave << ',' << mean.z() * wave
              << ',' << (cavity ? 0 : X.row(2).minCoeff() * radius) << ','
              << pool.contactArea * radius * radius << ',' << pool.depth * radius << ','
              << pool.mass.sum() * volume / rho << ',' << pool.minimum * volume << ','
              << wave * fastest << ',' << energy * pool.kinetic(pool.velocity) << ','
              << momentum * impulse.x() << ',' << momentum * impulse.z();
          for (Index i = 0; i < 3; ++i)
            out << ',' << dm[i] * first;
          for (Index i = 0; i < 3; ++i)
            out << ',' << integral[i] * first;
          out << ',' << (spin() - angular) * momentum * radius << ','
              << pool.torque * momentum * radius << ',' << dp.x() * momentum << ','
              << dp.z() * momentum << ',' << transfer * energy << ',' << work * energy
              << ',' << slip * wave << ',' << pool.defect * first / radius << ','
              << pool.penetration * radius << ',' << pool.shift * radius << ','
              << std::chrono::duration<Real>(std::chrono::steady_clock::now() - begin)
                   .count()
              << ',' << jmin << ',' << solid * energy << ',' << ball.m_selfEnergy * energy
              << ',' << loss * energy << ',' << pool.swept * first << ',' << pool.quality
              << ',' << pool.fits << ',' << pool.coverage << ',' << pool.repair * radius
              << ',' << attack << ',' << mass * density * volume << ',' << stretch << ',';
          if (loadImpulse.x() != 0 || loadImpulse.z() != 0)
          {
            out << std::atan2(-loadImpulse.x(), loadImpulse.z()) * 180 /
                std::numbers::pi_v<Real>;
          }
          out << ',' << rotation << std::endl;
          if (time % cadence == 0 || time == duration)
            pool.save(time / 1000, body, X);
          if (!out || !dp.allFinite())
            Alert::Exception() << "Invalid history." << Alert::Raise;
          if (time == duration)
            break;
          const Index ticks = std::min({dt, duration - time, cadence - time % cadence});
          const Real delta = ticks * 1.e-9 * wave / radius;
          if (rigid)
            V.row(2).array() -= gravity * delta / 2;
          Impact water(pool, delta);
          Field W;
          Real dissipated = 0, reaction = 0;
          if (faceted)
          {
            // Prescribed translation of the actual material triangulation.
            // Its mobility is zero. Keep the external support couple.
            water.start = X;
            water.arms = X + delta / 2 * V;
            for (auto& d : water.diagonal)
              d = Vector::Zero(m.size());
            water.material = [&](const Field& load) -> Field {
              reaction = 0;
              for (Index i = 0; i < X.cols(); ++i)
                reaction += Vec(water.arms.col(i)).cross(Vec(load.col(i))).y();
              return X + delta * V;
            };
          }
          else if (pool.solid)
          {
            water.diagonal = ball.m_inverse;
            // Approximate only the derivative of the contact response
            // by the diagonal of the viscous midpoint system.
            Vector weight = m;
            ball.integrate([&](const auto& K) {
              const Tensor F = K.deformation(X);
              const Tensor G = F.inverse().transpose();
              const Real scale =
                4 * delta * ball.m_viscosity * K.volume * F.determinant() / 9;
              for (Index j = 0; j < K.nodes.size(); ++j)
                weight[K.nodes[j]] += scale * (G * K.gradient.col(j)).squaredNorm();
              return true;
            });
            for (auto& d : water.diagonal)
              d.array() *= m.array() / weight.array();
            water.start = X;
            water.material = [&](const Field& impulse) {
              Field load = impulse;
              for (Index d = 0; d < 3; ++d)
                load.row(d).array() *= ball.m_inverse[d].transpose().array() / delta;
              load.row(2).array() -= gravity;
              const Index steps = (ticks + substep - 1) / substep;
              Field Y = X;
              W = V;
              dissipated = 0;
              water.arms = Field::Zero(3, V.cols());
              // Restoring the requested grid at aligned ticks keeps every
              // trial inside the current constant-impulse water interval.
              constexpr Index subdivisions = 1024;
              const Index units = bisect ? subdivisions : 1;
              Index span = units;
              for (Index j = 0; j < steps * units;)
              {
                Field stage;
                Index count;
                Real change;
                const Real parts = Real(steps * units) / span;
                if (!ball.advance(
                      Y, W, load, delta / parts, dissipated, count, change, stage))
                {
                  if (span == 1)
                    Alert::Exception() << "Material iteration failed." << Alert::Raise;
                  span /= 2;
                  std::ofstream("bisect.csv", std::ios::app)
                    << step << ',' << j << ',' << span << '\n';
                  continue;
                }
                water.arms += (Y - delta / (2 * parts) * stage) / parts;
                j += span;
                if (span < units && j % (2 * span) == 0)
                  span *= 2;
                ball.integrate([&](const auto& K) {
                  if (!(K.deformation(Y).determinant() > 0))
                    Alert::Exception() << "Invalid solid substep." << Alert::Raise;
                  return true;
                });
                checkSkin(body, Y);
              }
              return Y;
            };
          }
          std::vector<Tri> faces;
          Vector reactions;
          if (cloth && cloth->tracksWater())
            water.reactions = &reactions;
          if (traction)
          {
            faces = pool.surface;
            water.reactions = &reactions;
          }
          Vec force = water.solve(centre, V, rigid ? 1 / mass : 0, cavity, suction);
          if (traction)
          {
            force += traction.apply(pool, faces, reactions, m, ball.m_inverse, W, delta);
          }
          loadImpulse = force;
          impulse += force;
          if (fixed)
          {
            total -= force;
            angular -= faceted ? reaction : Vec::UnitY().cross(centre).dot(force);
          }
          total += water.support;
          total.z() -= pool.g * delta * pool.mass.sum();
          angular += water.moment;
          integral += delta * (pool.velocity * pool.mass);
          transfer += pool.transfer;
          work += water.work;
          slip = water.mismatch;

          if (!cavity)
          {
            if (!fixed)
            {
              total.z() -= gravity * delta * mass;
              angular += gravity * delta * mass * centre.x();
            }
            if (fixed || rigid)
            {
              X += delta * V;
              if (rigid)
              {
                V.row(2).array() -= gravity * delta / 2;
                angular += gravity * delta * delta / 2 * V.row(0).dot(m);
              }
            }
            else
            {
              X = pool.end;
              V = W;
              loss += dissipated;
              angular += gravity * delta * (water.arms.row(0).dot(m) - centre.x() * mass);
            }
          }
          if (cloth && cloth->tracksWater())
          {
            // Gravity above used the mass carried over the completed step.
            const Real lost = cloth->accept(pool.trace, reactions, ball.m_mass,
              ball.m_inverse, V);
            mass = m.sum();
            loss += lost;
            capture += lost;
          }
          time += ticks;
        }
      }
  };
}

int main(int argc, char** argv)
{
  using namespace Rodin;
  try
  {
    const bool bisect = argc > 17 && StringView(argv[argc - 1]) == "bisect";
    if (bisect)
      --argc;
    Optional<FreeSurface::Cover> cover;
    if (argc == 19 && StringView(argv[17]) != "q2" && StringView(argv[17]) != "G")
    {
      if (StringView(argv[2]) != "skip" || StringView(argv[16]) != "off")
        Alert::Exception() << "Expected skip and off for a cover." << Alert::Raise;
      const StringView name(argv[17]);
      if (name != "cf" && name != "ratio")
      {
        cover.emplace(name, std::stod(argv[18]));
        if (!*cover)
          cover.reset();
        argc -= 2;
      }
    }
    Real factor = 1;
    const bool scale = argc >= 19 && StringView(argv[argc - 2]) == "G";
    if (scale)
    {
      factor = std::stod(argv[argc - 1]);
      argc -= 2;
    }
    const bool friction = argc == 19 &&
      (StringView(argv[17]) == "cf" || StringView(argv[17]) == "ratio");
    if ((scale || bisect) &&
      (StringView(argv[2]) != "skip" || StringView(argv[16]) != "off" ||
        (argc > 17 && StringView(argv[17]) != "q2" && (scale || !friction))))
      Alert::Exception() << "Solid controls require a free slip shot." << Alert::Raise;
    if (argc < 11 || argc == 18 || argc > 19)
    {
      Alert::Exception() << "Expected mesh mode pitch dt_us end_us speed seed gap_mm "
                            "viscosity substep_us [off-centering [rounding [height "
                            "[backspin_rad_s [incidence_deg [off|probe|sealed|bound "
                            "[cf|ratio|cloth|pickup|knit|bridge|bulge value or q2 path]]]]]]] [G factor] [bisect]."
                         << Alert::Raise;
    }
    const auto h = std::stod(argv[3]), speed = std::stod(argv[6]);
    const auto ticks = [](const char* s) {
      const auto value = std::stod(s);
      return value > 0 ? static_cast<Index>(std::llround(1000 * value)) : Index(0);
    };
    const bool minmod = argc > 11 && StringView(argv[11]) == "minmod";
    const bool recovered = argc > 11 && StringView(argv[11]) == "recovered";
    const bool tangentCrest = argc > 12 && StringView(argv[12]) == "tangent";
    const Real flux = minmod || recovered ? 0
      : argc > 11                         ? std::stod(argv[11])
                                          : -1,
               rounding = argc > 12 && !tangentCrest ? std::stod(argv[12]) : 1;
    if (!((flux == -1 || (flux >= 0 && flux <= 1)) && rounding >= 0))
      Alert::Exception() << "Invalid transport parameters." << Alert::Raise;
    const auto dt = ticks(argv[4]), substep = ticks(argv[10]);
    if (!(h > 0 && dt && substep && speed >= 0))
    {
      Alert::Exception()
        << "Expected positive pitch and time steps and nonnegative speed."
        << Alert::Raise;
    }
    const Real incidence = argc > 15  ? std::stod(argv[15])
      : StringView(argv[2]) == "skim" ? 10
                                      : 32;
    if (!(incidence >= 0 && incidence <= 90))
      Alert::Exception() << "Expected incidence in [0, 90] degrees." << Alert::Raise;
    const StringView rule = argc > 16 ? argv[16] : "off";
    using FreeSurface::Suction;
    Suction suction = Suction::Off;
    if (rule == "sealed")
      suction = Suction::Sealed;
    else if (rule == "bound")
      suction = Suction::Bound;
    else if (rule == "probe")
      suction = Suction::Probe;
    else if (rule != "off")
      Alert::Exception() << "Unknown suction rule." << Alert::Raise;
    FreeSurface::Traction traction;
    const bool quadratic = argc == 19 && StringView(argv[17]) == "q2";
    if (quadratic && (StringView(argv[2]) != "skip" || suction != Suction::Off))
      Alert::Exception() << "Expected skip and off with Q2." << Alert::Raise;
    if (argc == 19 && !quadratic)
    {
      const Real value = std::stod(argv[18]);
      if (StringView(argv[2]) != "skip" || suction != Suction::Off ||
        !std::isfinite(value) || value < 0)
        Alert::Exception() << "Invalid tangential experiment." << Alert::Raise;
      if (StringView(argv[17]) == "cf")
        traction.quadratic = value;
      else if (StringView(argv[17]) == "ratio")
        traction.proportional = value;
      else
        Alert::Exception() << "Unknown tangential law." << Alert::Raise;
    }
    MMG::Mesh mesh;
    mesh.load(argv[1], IO::FileFormat::MEDIT);
    if (cover && cover->slope())
    {
      for (Index i = 0; i < mesh.getVertexCount(); ++i)
      {
        const auto x = mesh.getVertexCoordinates(i);
        mesh.setVertexCoordinates(i, cover->height(FreeSurface::Vec(x[0], x[1], x[2])), 2);
      }
    }
    FreeSurface::Ball ball(
      mesh, true, 0, 64, std::stod(argv[9]), 6, quadratic ? argv[18] : nullptr, factor);
    FreeSurface::Entry::run(ball, argv[2], h, dt, ticks(argv[5]), speed,
      std::stoul(argv[7]), std::stod(argv[8]) * 0.001 / FreeSurface::radius, substep,
      flux, minmod, recovered, rounding, tangentCrest, argc <= 13 || std::stoi(argv[13]),
      argc > 14 ? std::stod(argv[14]) : 0, incidence, suction, traction, bisect,
      std::move(cover));
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}
