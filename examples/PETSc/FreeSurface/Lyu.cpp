/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/Lyu.cpp
 * @brief A free steel sphere on the fitted P1 water mesh.
 *
 * Arguments are speed (m/s), incidence (degrees), horizontal and vertical
 * pitch, fine layer thickness, downstream reach and wall clearance (radii),
 * step and end time (microseconds), signed peripheral/launch speed and
 * shear limit. Append dense to check the original small-domain projection
 * or window to move the mesh by whole columns. Use guard to repair
 * outlet geometry after the shift. Use ale to also
 * reposition vertices tangentially on the translation time scale.
 * Use layers to relax interior drift on the same time scale. Use walls
 * for that case with zero velocity on the outer side and bottom.
 * The driven mode prescribes constant velocity on the layers mesh.
 * The reference mode uses the dimensionless groups of a 22.23 mm radius
 * sphere at the given speed. Lengths and times in the files and arguments
 * retain the 3.5 mm model scale. It also writes geometric contact normals.
 * Use referenceBox to vary the sides at fixed depth (4.5 radii).
 * Use drop for vertical entry with free translation, the 578 g test mass
 * and its weight at the same similarity scale. Impulses use model units.
 * The sector and sectorDrop modes use two mirrors and the transverse
 * grading in both horizontal directions. History contains full loads.
 * Cuts and both loss ledgers cover one sector. WaterAudit reflects y only.
 * The gradedTank diagnostic grades x like y on the half tank. Use gradedShape
 * to additionally scale mesh quality targets by initial shape, or referenceShape
 * for that change alone. The still and stillShape controls apply only the
 * mesh step with zero fields, before and after the latter change. Use
 * gradedRescue to try the carried retreat on a remaining inversion.
 * Set RODIN_ENTRY_BUDGET to record the natural water transfers and power
 * balance in the reference tests without scheduling additional remeshing.
 * Plunge allows one full frame of descent after the top crosses
 * still water. Use drivenDeep to check its increased floor clearance
 * and through to continue past that immersion event.
 * The tall and drivenTall variants double the floor depth but
 * keep the same observation depth as the 4.5 R tests.
 * A diagnostic keyword changes a single water treatment. For replay,
 * append a text file of step number and mean x and z speeds in m/s.
 */
#include "Impact.h"
#include "WaterAudit.h"
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>

namespace FreeSurface
{
  class Steel
  {
    // SI mass of both halves. Use a uniform solid sphere, I = 2mR²/5.
    static constexpr Real kg = 0.001397;
    static constexpr Real mass = kg / (2 * density * radius * radius * radius);
    static constexpr Real inertia = 2 * mass / 5;

    /**
     * Apply paired shear impulses after the normal step and water transfer.
     * Each is capped by the load ratio and by zero relative slip in the
     * selected tangent direction. Positive rotation is about +y.
     */
    static Vec shearStep(Basin& pool, const std::vector<Tri>& before,
      const Vector& loads, Real ratio, Vec& U, Real& omega)
    {
      if (before.size() != pool.surface.size() || loads.size() != pool.trace.size())
        Alert::Exception() << "Lost water witness." << Alert::Raise;
      UnorderedMap<Tri, Index> face;
      for (Index i = 0; i < before.size(); ++i)
        face[before[i]] = i;
      Vec sum = Vec::Zero();
      for (Index i = 0; i < pool.trace.size(); ++i)
      {
        if (loads[i] <= 0)
          continue;
        const auto& cut = pool.trace[i];
        const auto& t = pool.surface[face.at(cut.water)];
        const Vec arm = Vec::UnitY().cross(cut.normal);
        Vec slip = U + omega * arm;
        for (Index j = 0; j < 3; ++j)
        {
          for (Index d = 0; d < 3; ++d)
          {
            if (!pool.fixed(t[j], d))
              slip[d] -= cut.hat[j] * pool.velocity(d, t[j]);
          }
        }
        slip -= slip.dot(cut.normal) * cut.normal;
        const Real speed = slip.norm();
        if (speed == 0)
          continue;
        const Vec tangent = slip / speed;
        const Real moment = tangent.dot(arm);
        Real mobility = (tangent.x() * tangent.x() + tangent.z() * tangent.z()) / mass +
          moment * moment / inertia;
        for (Index j = 0; j < 3; ++j)
        {
          for (Index d = 0; d < 3; ++d)
          {
            if (!pool.fixed(t[j], d))
            {
              const Real value = tangent[d] * cut.hat[j];
              mobility += value * value / pool.mass[t[j]];
            }
          }
        }
        const Real amount = std::min(ratio * loads[i], speed / mobility);
        const Vec impulse = -amount * tangent;
        omega -= amount * moment / inertia;
        sum += impulse;
        U += impulse / mass;
        U.y() = 0;
        for (Index j = 0; j < 3; ++j)
        {
          for (Index d = 0; d < 3; ++d)
          {
            if (!pool.fixed(t[j], d))
              pool.velocity(d, t[j]) -= cut.hat[j] * impulse[d] / pool.mass[t[j]];
          }
        }
      }
      return sum;
    }

    // Applying a varying displacement envelope can pinch a tetrahedron
    // where the wake has a steep free surface. Correct the signed volumes
    // inside the outgoing layer only. Do not move a vertex near steel.
    static Real outlet(Basin& pool, const Points& reference, Real centre, Real buffer)
    {
      constexpr Index passes = 64;
      constexpr Real fraction = 0.05; // Minimum target relative to the still mesh.
      Real shift = 0;
      for (Index pass = 0; pass < passes; ++pass)
      {
        bool changed = false;
        for (const auto& t : pool.wet)
        {
          if (reference[t[0]].x() - pool.low.x() > buffer + pool.h)
            continue;
          const Tensor A = edges(pool.x, t);
          const Real det = A.determinant();
          const Real target = fraction * edges(reference, t).determinant();
          if (det >= target)
            continue;
          Math::FixedSizeMatrix<Real, 3, 4> B;
          for (Index j = 0; j < 3; ++j)
            B.col(j + 1) = A.col((j + 1) % 3).cross(A.col((j + 2) % 3));
          B.col(0) = -B.rightCols<3>().rowwise().sum();
          for (Index j = 0; j < 4; ++j)
          {
            const Index i = t[j];
            const Real d = reference[i].x() - pool.low.x();
            if (d == 0 || d > buffer || centre - pool.x[i].x() < 1 + pool.h)
              B.col(j).setZero();
            for (Index k = 0; k < 3; ++k)
            {
              if (pool.fixed(i, k))
                B(k, j) = 0;
            }
          }
          if (B.squaredNorm() == 0)
            continue;
          const Real step =
            std::min((2 * target - det) / B.squaredNorm(), pool.h / (8 * B.norm()));
          for (Index j = 0; j < 4; ++j)
            pool.x[t[j]] += step * B.col(j);
          shift = std::max(shift, step * B.norm());
          changed = true;
        }
        if (!changed)
          break;
      }
      return shift;
    }

    /**
     * Move one column forward in the undisturbed coordinates. Copy the
     * overlap exactly except in the trailing layer. There taper displacements
     * and speeds as columns leave the mesh.
     * Append a column of still water. Account for exported water separately.
     * Set RODIN_WINDOW_SNAPSHOT to record geometry when a shift fails.
     */
    static Optional<Real> translate(Basin& pool, const Points& reference, Index stride,
      const Vec& position, bool repair, Real width)
    {
      if (pool.fits || reference.size() != pool.x.size())
        Alert::Exception() << "Window lost column connectivity." << Alert::Raise;
      const bool capture = std::getenv("RODIN_WINDOW_SNAPSHOT") != nullptr;
      const Points incoming = pool.x;
      const Field velocity = pool.velocity;
      const Real centre = position.x();
      const auto obstacle = pool.obstacle;
      pool.obstacle = position - pool.h * Vec::UnitX();
      // The reference grid, not a possibly displaced coordinate, identifies
      // each wall. Reject a free vertex crossing onto a wall as well.
      const auto valid = [&]() {
        for (Index i = 0; i < reference.size(); ++i)
        {
          for (Index k = 0; k < 3; ++k)
          {
            const Real q = reference[i][k], x = pool.x[i][k];
            if (q == pool.low[k] || (k != 2 && q == pool.high[k]))
            {
              if (x != q)
                return false;
            }
            else if (!(x > pool.low[k] && (k == 2 || x < pool.high[k])))
              return false;
          }
        }
        for (const auto& t : pool.wet)
        {
          if (!(edges(pool.x, t).determinant() > 0))
            return false;
        }
        return pool.crossings().empty() &&
          pool.check(incoming, Basin::Gap::Measure) <= gapTolerance * pool.h;
      };
      // Each retry keeps an additional column at full displacement and
      // velocity. The final candidate damps only the new rear wall.
      for (Real buffer = width;; buffer = std::max(pool.h, buffer - pool.h))
      {
        Real nearest = pool.high.x();
        for (Index i = 0; i < reference.size(); ++i)
        {
          const Vec& q = reference[i];
          if (q.x() == pool.high.x())
          {
            pool.x[i] = q;
            pool.velocity.col(i).setZero();
            continue;
          }
          const Index j = i + stride;
          const Real d = q.x() - pool.low.x();
          const auto envelope = [&](Real s) {
            const Real z = std::min(buffer, s) / buffer;
            return z * z * (3 - 2 * z);
          };
          const Real fraction = std::min(buffer, d) / std::min(buffer, d + pool.h);
          const Real weight =
            pool.columns ? envelope(d) / envelope(d + pool.h) : fraction * fraction;
          if (weight < 1)
            nearest = std::min(nearest, centre - incoming[j].x());
          pool.x[i] = q + weight * (incoming[j] - reference[j]);
          pool.velocity.col(i) = weight * velocity.col(j);
        }
        const Points tapered = capture && buffer == width ? pool.x : Points{};
        const Real shift = repair ? outlet(pool, reference, centre - pool.h, buffer) : 0;
        if (valid())
        {
          pool.obstacle = obstacle;
          pool.measure();
          if (shift > 0)
          {
            std::ofstream("outlet.csv", std::ios::app)
              << pool.interval << ',' << shift << '\n';
          }
          if (buffer < width)
          {
            std::ofstream("retry.csv", std::ios::app)
              << pool.interval << ',' << buffer << ',' << pool.minimum << '\n';
          }
          return nearest;
        }
        if (capture && buffer == width)
        {
          std::ofstream metadata("window-failure.txt");
          metadata << std::setprecision(std::numeric_limits<Real>::max_digits10)
                   << "interval " << pool.interval << '\n'
                   << "stride " << stride << '\n'
                   << "centre " << centre << '\n'
                   << "pitch " << pool.h << '\n'
                   << "buffer " << buffer << '\n'
                   << "repair " << repair << '\n';
          std::ofstream vertices("window-failure-vertices.csv");
          vertices << "rx,ry,rz,ix,iy,iz,tx,ty,tz,x,y,z\n"
                   << std::setprecision(std::numeric_limits<Real>::max_digits10);
          for (Index vertex = 0; vertex < reference.size(); ++vertex)
          {
            const std::array<const Points*, 4> states{
              &reference, &incoming, &tapered, &pool.x};
            for (Index state = 0; state < states.size(); ++state)
            {
              const Vec& position = (*states[state])[vertex];
              vertices << position.x() << ',' << position.y() << ',' << position.z()
                       << (state + 1 == states.size() ? '\n' : ',');
            }
          }
          std::ofstream cells("window-failure-cells.csv");
          cells << "a,b,c,d\n";
          for (const auto& cell : pool.wet)
            cells << cell[0] << ',' << cell[1] << ',' << cell[2] << ',' << cell[3] << '\n';
          std::ofstream faces("window-failure-surface.csv");
          faces << "a,b,c\n";
          for (const auto& face : pool.surface)
            faces << face[0] << ',' << face[1] << ',' << face[2] << '\n';
        }
        if (buffer <= pool.h)
          break;
      }
      // A valid translation need not exist. Keep the entire old basin,
      // including its mass, and retry after the next physical step.
      pool.obstacle = obstacle;
      pool.x = incoming;
      pool.velocity = velocity;
      std::ofstream("retry.csv", std::ios::app)
        << pool.interval << ",deferred," << pool.minimum << '\n';
      return {};
    }

    public:
      /// Replay the archived W7 column shift with synthetic slip velocities.
      static void replayWindow()
      {
        // The archive stores coordinates and topology but no velocity.
        // Use the same grading as E2 and verify connectivity independently.
        constexpr Real side = 3, floor = 4.5, layer = 0.75;
        Real h, buffer;
        Vec centre = Vec::Zero();
        Index stride, interval;
        if (!(std::cin >> h >> stride >> interval >> centre.x() >> centre.z() >> buffer))
          Alert::Exception() << "Missing shift data." << Alert::Raise;
        Basin pool(h, Vec(-side, 0, -floor), Vec(side, side, side), 0, false, side, h,
          layer);
        const Points reference = pool.x;
        pool.columns = &reference;
        pool.interval = interval;
        for (Index i = 0; i < reference.size(); ++i)
        {
          for (Index k = 0; k < 3; ++k)
          {
            Real q;
            if (!(std::cin >> q) || q != reference[i][k])
              Alert::Exception() << "Reference grid mismatch." << Alert::Raise;
          }
          for (Index k = 0; k < 3; ++k)
          {
            if (!(std::cin >> pool.x[i][k] >> pool.velocity(k, i)))
              Alert::Exception() << "Missing nodal data." << Alert::Raise;
          }
        }
        const auto verify = [](const auto& elements) {
          for (const auto& t : elements)
          {
            for (Index i : t)
            {
              Index j;
              if (!(std::cin >> j) || i != j)
                Alert::Exception() << "Connectivity mismatch." << Alert::Raise;
            }
          }
        };
        verify(pool.wet);
        verify(pool.surface);
        pool.measure();
        if (!pool.crossings().empty())
          Alert::Exception() << "Invalid incoming surface." << Alert::Raise;
        const Real initial = pool.mass.sum();
        const Vec momentum = pool.velocity * pool.mass;
        const auto gap = translate(pool, reference, stride, centre, true, buffer);
        if (!gap)
          Alert::Exception() << "Replay did not advance." << Alert::Raise;
        const Vec change = (kg * wave / mass) * (pool.velocity * pool.mass - momentum);
        std::cout << std::setprecision(std::numeric_limits<Real>::max_digits10)
                  << (kg / mass) * (pool.mass.sum() - initial) << ' ' << change.x()
                  << ' ' << change.z() << '\n';
        for (Index i = 0; i < reference.size(); ++i)
        {
          std::cout << pool.x[i].transpose() << ' ' << pool.velocity.col(i).transpose()
                    << '\n';
        }
      }

      static void run(Real speed, Real angle, Real h, Real hz, Real layer, Real length,
        Real width, Real us, Real end, Real spin, Real friction, StringView mode,
        StringView diagnostic, std::istream* motion)
      {
        const auto begin = std::chrono::steady_clock::now();
        const Real radians = angle * std::numbers::pi_v<Real> / 180;
        Vec X(0, 0, 1), U = speed / wave * Vec(std::cos(radians), 0, -std::sin(radians));
        const bool quadrant = mode == "sector" || mode == "sectorDrop";
        const bool drop = mode == "drop" || mode == "sectorDrop";
        const bool fixedDepth = mode == "referenceBox" || drop || quadrant;
        const bool benchmark = mode == "reference" || fixedDepth;
        if ((drop || quadrant) && angle != 90)
          Alert::Exception() << "Expected a vertical drop." << Alert::Raise;
        if (benchmark && angle == 90)
          U.x() = 0;
        const Vec initial = U;
        Real omega = spin * speed / wave;
        // Antolik et al., rigid drop. Keep M/(rho R^3) unchanged and
        // use the mass of the represented sector in the contact solve.
        constexpr Real noseRadius = 0.02223, dropKg = 0.578;
        constexpr Real ratio = noseRadius / radius;
        const Real modelKg = drop ? dropKg / (ratio * ratio * ratio) : kg;
        const Real sectors = quadrant ? 4 : 2;
        const Real bodyMass =
          drop ? modelKg / (sectors * density * radius * radius * radius) : mass;
        const Real unit = (sectors / 2) * (kg * wave / mass);
        const bool tall = mode == "tall" || mode == "drivenTall";
        const bool driven = mode == "driven" || mode == "drivenDeep" ||
          mode == "drivenTall" || motion || (benchmark && !drop);
        Vec prescribed = initial;
        const Real acceleration = driven ? 0 : gravity * (drop ? ratio : 1);
        if ((driven || drop) && (friction != 0 || spin != 0))
          Alert::Exception() << "Translation test requires slip." << Alert::Raise;
        const bool window = mode != "strip" && mode != "dense";
        const Real side = window ? h * std::ceil(width / h) : width;
        const bool plunge = mode == "plunge" || mode == "drivenDeep";
        const bool deep = plunge || mode == "through" || tall || benchmark;
        constexpr Real depth = 4.5; // R1 reference floor depth in radii.
        const Real limit = fixedDepth ? depth : deep ? std::max(width, depth) : width;
        const Real floor = tall ? 2 * limit : limit;
        const bool rescue = diagnostic == "gradedRescue";
        const bool graded = diagnostic == "gradedTank" || diagnostic == "gradedShape" || rescue;
        const bool still = diagnostic == "still" || diagnostic == "stillShape";
        const bool shape = diagnostic == "referenceShape" || diagnostic == "gradedShape" ||
          diagnostic == "stillShape" || rescue;
        if ((graded || shape || still) && (!benchmark || angle != 90 || quadrant))
          Alert::Exception() << "Expected vertical half-tank test." << Alert::Raise;
        Basin pool(h, Vec(quadrant ? 0 : -side, 0, -floor),
          Vec(window ? side : length + side, width, width), 0, false,
          quadrant || graded ? Basin::strip : window ? side : length, hz, layer);
        pool.quadrant = quadrant;
        pool.gradedTank = graded;
        pool.referenceShape = shape;
        std::ofstream contacts;
        Optional<WaterAudit> budget;
        if (benchmark)
        {
          if (std::getenv("RODIN_ENTRY_BUDGET"))
          {
            budget.emplace(0, Index(std::ceil(end / us)));
            pool.audit = &*budget;
          }
          // At fixed speed and density, gR, mu/R and sigma/R determine
          // Froude, Reynolds and Weber numbers in the water equation.
          pool.g *= ratio;
          pool.waterViscosity /= ratio;
          pool.surfaceTension /= ratio;
          contacts.open("touch.csv");
          contacts << "step,nx,ny,nz\n" << std::setprecision(16);
        }
        const Points reference = window ? pool.x : Points{};
        if (mode == "ale" || mode == "layers" || mode == "walls" || driven || deep)
        {
          pool.columns = &reference;
          pool.speedScale = speed / wave;
          pool.layered = mode != "ale";
          pool.stick = mode == "walls";
        }
        Index stride = 0;
        while (stride < reference.size() && reference[stride].x() == -side)
          ++stride;
        Real origin = 0;
        std::ofstream shifts("window.csv");
        shifts << "step,x_R,water_kg_change,px_Ns_change,pz_Ns_change,nearest_R\n"
               << std::setprecision(16);
        // Keep the original rigid grading and solver on the short control.
        if (mode == "dense")
          pool.corridor = 0;
        pool.height = false;
        Suction suction = Suction::Off;
        // Shorten the outgoing taper at fixed walls for a clearance check.
        constexpr Real standardBuffer = 1.5; // Radii at the rear wall.
        Real buffer = standardBuffer;
        // Single changes for the paired free and prescribed load tests.
        if (diagnostic == "smooth" || diagnostic == "interface" ||
          diagnostic == "focus" || diagnostic == "combined" || diagnostic == "carry" ||
          diagnostic == "guarded" || diagnostic == "graded" || diagnostic == "preserve" ||
          diagnostic == "arc" || diagnostic == "arcCarry")
        {
          const bool all = diagnostic == "combined" || diagnostic == "guarded";
          pool.movingRetreat = diagnostic == "carry" || diagnostic == "guarded" ||
            diagnostic == "graded" || diagnostic == "preserve" ||
            diagnostic == "arcCarry";
          pool.meridian = diagnostic == "arc" || diagnostic == "arcCarry";
          if (diagnostic == "smooth" || all)
          {
            pool.flux = 1;
            pool.recovered = pool.quadraticDiffusion = true;
          }
          if (diagnostic == "interface" || all || diagnostic == "preserve")
            pool.surfaceRepair = pool.tangentCrest = true;
          pool.followFront = diagnostic == "focus" || all || diagnostic == "graded";
        }
        else if (diagnostic == "sharp")
          pool.rounding = 0;
        else if (diagnostic == "tangent")
          pool.tangentCrest = true;
        else if (diagnostic == "height")
          pool.height = true;
        else if (diagnostic == "midpoint")
          pool.flux = 1;
        else if (diagnostic == "central")
          pool.flux = 0;
        else if (diagnostic == "integrate" || diagnostic == "galerkin")
        {
          pool.integrateFlux = true;
          if (diagnostic == "galerkin")
            pool.flux = 0;
        }
        else if (diagnostic == "material" || diagnostic == "centralMaterial" || graded ||
          shape || still)
        {
          pool.materialSurface = true;
          // Material surface motion bypasses the meridional slide. Its
          // inversion fallback uses the actual translation only on failure.
          pool.meridian = rescue;
          if (diagnostic != "material")
            pool.flux = 0;
        }
        else if (diagnostic == "recover")
        {
          pool.flux = 1;
          pool.recovered = true;
        }
        else if (diagnostic == "relax")
          pool.speedScale /= 2;
        else if (diagnostic == "pressure")
          pool.subscale /= 2;
        else if (diagnostic == "tight")
          pool.rigidCut /= 4;
        else if (diagnostic == "sweep")
          pool.rigidStations *= 2;
        else if (diagnostic == "outlet")
          buffer /= 2;
        else if (diagnostic == "repair")
          pool.tangentialRepair = true;
        else if (diagnostic == "inviscid")
          pool.waterViscosity = 0;
        else if (diagnostic == "capillary")
          pool.surfaceTension = 0;
        else if (diagnostic == "sealed" || diagnostic == "bound" ||
          diagnostic == "centralBound")
        {
          if (diagnostic == "centralBound")
            pool.flux = 0;
          if (friction != 0)
            Alert::Exception() << "Use slip for the opening check." << Alert::Raise;
          suction = diagnostic == "sealed" ? Suction::Sealed : Suction::Bound;
        }
        else if (diagnostic != "base")
          Alert::Exception() << "Unknown water diagnostic." << Alert::Raise;
        if (still)
        {
          // Isolate geometric motion at tangency without a pressure solve.
          pool.obstacle = X;
          const Real dt = us * 1.e-6 * wave / radius;
          const Index n = pool.x.size();
          const Real initialMass = pool.mass.sum();
          pool.move(dt, Vector::Zero(n), Field::Zero(3, n), 0);
          Real change = 0;
          for (Index i = 0; i < n; ++i)
            change = std::max(change, (pool.x[i] - reference[i]).norm());
          std::cout << std::setprecision(16) << "motion_R " << change << " mass_change "
                    << pool.mass.sum() - initialMass << " speed "
                    << pool.velocity.colwise().norm().maxCoeff() << std::endl;
          return;
        }
        Vec impulse = Vec::Zero(), drag = Vec::Zero();
        Real normal = 0;
        std::ofstream out("history.csv");
        out << "step,time,x,z,vx,vz,omega,ix,iz,tx,tz,normal,wet,penetration,defect,"
               "volume,nodes,cells,fits,qmin,wall,"
            << (driven ? "velocity_error_m_s" : "closure") << '\n'
            << std::setprecision(16);
        const Real volume = radius * radius * radius / rho;
        Optional<Real> exitTime, immersed;
        // Allow one more 10 kHz frame to detect continuing spray load.
        constexpr Real frame = 100;
        for (Index k = 0;; ++k)
        {
          const Real time = k * us;
          const Vec balance = modelKg * (wave * (U - initial) +
            time * 1.e-6 * 9.81 * (drop ? ratio : 1) * Vec::UnitZ());
          const Real closure = std::hypot(
            balance.x() - impulse.x() * unit, balance.z() - impulse.z() * unit);
          out << k << ',' << time * 1.e-6 << ',' << radius * (origin + X.x()) << ','
              << radius * X.z() << ',' << wave * U.x() << ',' << wave * U.z() << ','
              << omega * wave / radius << ',' << impulse.x() * unit << ','
              << impulse.z() * unit << ',' << drag.x() * unit << ',' << drag.z() * unit
              << ',' << normal * unit << ',' << sectors * pool.contactArea * radius * radius
              << ',' << pool.penetration * radius << ',' << pool.defect << ','
              << sectors * pool.mass.sum() * volume << ',' << pool.x.size() << ','
              << pool.wet.size() << ',' << pool.fits << ',' << pool.quality << ','
              << std::chrono::duration<Real>(std::chrono::steady_clock::now() - begin)
                   .count()
              << ',' << (driven ? wave * (U - prescribed).norm() : closure) << std::endl;
          if (!out || !U.allFinite() || !X.allFinite() || !std::isfinite(omega))
            Alert::Exception() << "Invalid steel trajectory." << Alert::Raise;
          if (X.z() >= 1 && U.z() > 0 && !exitTime)
            exitTime = time;
          if (exitTime && time >= *exitTime + frame)
          {
            std::cout << "exit" << std::endl;
            break;
          }
          if (plunge && X.z() <= -1 && U.z() < 0)
          {
            if (!immersed)
              immersed = time;
            if (time >= *immersed + frame && X.z() - 2 > -floor)
            {
              std::cout << "immersed" << std::endl;
              break;
            }
          }
          else
            immersed.reset();
          if (origin + X.x() + 1 >= length || X.z() - 2 <= -limit || time >= end)
          {
            std::cout << "limit" << std::endl;
            break;
          }
          const Real dt = us * 1.e-6 * wave / radius;
          if (motion)
          {
            Index step;
            Real vx, vz;
            if (!(*motion >> step >> vx >> vz) || step != k + 1 || !std::isfinite(vx) ||
              !std::isfinite(vz))
            {
              Alert::Exception() << "Missing prescribed step " << k + 1 << Alert::Raise;
            }
            prescribed = Vec(vx, 0, vz) / wave;
            U = prescribed;
          }
          U.z() -= acceleration * dt / 2;
          if (window && X.x() >= h)
          {
            const Real beforeMass = pool.mass.sum();
            const Vec momentum = pool.velocity * pool.mass;
            const auto nearest =
              translate(pool, reference, stride, X, mode != "window", buffer);
            if (nearest)
            {
              X.x() -= h;
              origin += h;
              const Vec change = unit * (pool.velocity * pool.mass - momentum);
              shifts << k << ',' << origin << ','
                     << kg * (pool.mass.sum() - beforeMass) / mass << ',' << change.x()
                     << ',' << change.z() << ',' << *nearest << '\n';
            }
            else if (X.x() + 1 + h >= pool.high.x())
              Alert::Exception() << "Window exhausted forward clearance." << Alert::Raise;
          }
          Field velocity(3, 1);
          velocity.col(0) = U;
          Vector loads;
          std::vector<Tri> before;
          if (friction > 0)
            before = pool.surface;
          Impact water(pool, dt);
          water.reactions = &loads;
          impulse += water.solve(X, velocity, driven ? 0 : 1 / bodyMass, false, suction);
          if (pool.stick)
          {
            // The final momentum correction in the ALE transfer redistributes
            // velocity over the whole mesh. Assign any residual on the
            // stationary wall to the support before the next viscous step.
            for (Index i = 0; i < pool.x.size(); ++i)
            {
              if (pool.x[i].y() == pool.high.y() || pool.x[i].z() == pool.low.z())
                pool.velocity.col(i).setZero();
            }
          }
          normal += loads.sum();
          U = velocity.col(0);
          X += dt * U;
          if (benchmark)
          {
            // Gap::Touch uses the final triangles. Swept impulse normals
            // in cuts.csv can belong to an earlier instant in the step.
            pool.trace.clear();
            pool.check(pool.x, Basin::Gap::Touch);
            for (const auto& cut : pool.trace)
            {
              contacts << k + 1 << ',' << cut.normal.x() << ',' << cut.normal.y()
                       << ',' << cut.normal.z() << '\n';
            }
          }
          if (friction > 0)
          {
            const Vec change = shearStep(pool, before, loads, friction, U, omega);
            impulse += change;
            drag += change;
          }
          U.z() -= acceleration * dt / 2;
        }
      }
  };
}

int main(int argc, char** argv)
{
  using namespace Rodin;
  try
  {
    if (argc == 2 && StringView(argv[1]) == "--window-replay")
    {
      FreeSurface::Steel::replayWindow();
      return EXIT_SUCCESS;
    }
    const bool replay = argc == 15 && StringView(argv[12]) == "replay";
    if (argc != 12 && !replay &&
      !((argc == 13 || argc == 14) &&
        (StringView(argv[12]) == "dense" || StringView(argv[12]) == "window" ||
          StringView(argv[12]) == "ale" || StringView(argv[12]) == "guard" ||
          StringView(argv[12]) == "layers" || StringView(argv[12]) == "walls" ||
          StringView(argv[12]) == "plunge" || StringView(argv[12]) == "through" ||
          StringView(argv[12]) == "tall" || StringView(argv[12]) == "drivenTall" ||
          StringView(argv[12]) == "reference" || StringView(argv[12]) == "drop" ||
          StringView(argv[12]) == "referenceBox" || StringView(argv[12]) == "sector" ||
          StringView(argv[12]) == "sectorDrop" ||
          StringView(argv[12]) == "drivenDeep" || StringView(argv[12]) == "driven")))
    {
      Alert::Exception() << "Expected v angle h hz layer reach width dt_us end_us spin "
                            "ratio "
                            "[dense|window|ale|guard|layers|walls|plunge|through|driven|"
                            "drivenDeep|tall|drivenTall|reference|referenceBox|drop|"
                            "sector|sectorDrop|replay] "
                            "[diagnostic] [path]."
                         << Alert::Raise;
    }
    std::array<Real, 11> a;
    for (Index i = 0; i < a.size(); ++i)
    {
      a[i] = std::stod(argv[i + 1]);
      if (!std::isfinite(a[i]) || (i < 9 && a[i] <= 0))
        Alert::Exception() << "Invalid steel input." << Alert::Raise;
    }
    const StringView mode = argc >= 13 ? StringView(argv[12]) : StringView("strip");
    const bool vertical = mode == "reference" || mode == "referenceBox" ||
      mode == "drop" || mode == "sector" || mode == "sectorDrop";
    if (a[1] > 90 || (a[1] == 90 && !vertical) ||
      a[5] <= 1 || a[6] <= 2 || a[10] < 0)
      Alert::Exception() << "Invalid incidence, box or shear." << Alert::Raise;
    std::ifstream motion;
    if (replay)
      motion.open(argv[14]);
    FreeSurface::Steel::run(a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9],
      a[10], mode,
      argc >= 14 ? StringView(argv[13]) : StringView("base"), replay ? &motion : nullptr);
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}
