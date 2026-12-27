/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/Entry.cpp
 * @brief A half ball at a fitted water surface with ambient pressure.
 *
 * Arguments are half-ball mesh, case (plunge, rigid, drop, skip), water pitch
 * in radii, step and duration in microseconds, speed in m/s, wetting distance
 * and initial gap in mm, viscosity in Pa s and solid step limit in microseconds.
 * Fractional step limits are rounded to the nearest nanosecond.
 * Append p0 to impose zero gauge pressure strongly on the free surface
 * or flux for a common transport of water mass and momentum.
 */
#include "Ball.h"
#include "Impact.h"

namespace FreeSurface
{
  /**
   * @brief Slip coupling on an intact material triangulation.
   *
   * ## Architecture
   *
   * Hold impulse rate constant during the material substeps. Match the
   * resulting average normal speed to the water endpoint on compressed
   * nodes. At zero load the surfaces can separate. Recut after convergence.
   */
  class Entry
  {
    public:
      /// Run @p ball in @p mode with spacing @p h, maximum steps @p dt and @p substep until @p duration in nanoseconds, speed @p speed, film @p film and gap @p gap. Select the water variant with @p option.
      static void run(Ball& ball, StringView mode, Real h, Index dt, Index duration,
        Real speed, Real film, Real gap, Index substep, StringView option)
      {
        const auto begin = std::chrono::steady_clock::now();
        constexpr Real angle = 32 * std::numbers::pi_v<Real> / 180;
        constexpr Real energy = shear * radius * radius * radius;
        const Real momentum = energy / wave;
        const bool shot = mode == "skip", fixed = mode == "plunge",
                   rigid = mode == "rigid";
        if (!shot && !rigid && !fixed && mode != "drop")
          Alert::Exception() << "Unknown entry mode." << Alert::Raise;
        Field X = ball.m_X;
        X.row(2).array() += 1 + gap;
        const auto& m = ball.m_mass;
        const Real mass = m.sum();
        Field V = Field::Zero(3, X.cols());
        V.row(2).setConstant(-speed * (shot ? std::sin(angle) : 1) / wave);
        if (shot)
          V.row(0).setConstant(speed * std::cos(angle) / wave);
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
        checkSkin(body, X);
        const Vec low = shot ? Vec(-8, 0, -10) : Vec(-6, 0, mode == "drop" ? -12 : -6);
        const Vec high = shot ? Vec(24, 10, 18) : Vec(6, 6, 6);
        Basin pool(body, X, h, film, low, high);
        std::ofstream positions("position.bin", std::ios::binary);
        std::ofstream out("history.csv");
        out
          << "step,time,x,z,vx,vz,bottom,wet,projected,depth,lambda,stretch,jmin,jmax,"
             "volume,det,wet_cells,fits,umax,iterations,substeps,residual,work,ix,iz,"
             "kinetic,elastic,fluid,solid_loss,fluid_loss,pressure,transient,capillary,"
             "gravity,actuator,raw,transfer,closure,px,pz,wall,scale,shift,attack,aspect,"
             "self,peak_self,pending_z"
          << std::endl
          << std::setprecision(16);
        Real diss = 0, diff = 0, pressure = 0, transient = 0, cap = 0, grav = 0,
             drive = 0, raw = 0, remap = 0;
        Real defect = 0, work = 0, peak = 0;
        Vec impulse = Vec::Zero(), external = Vec::Zero();
        const Vec start = V * m;
        const Real initial = V.colwise().squaredNorm().dot(m) / 2;
        Index time = 0, iterations = 0, steps = 0;
        constexpr Index cadence = 50000; // 50 microseconds in nanoseconds.
        for (Index step = 0;; ++step)
        {
          const Vec centre = X * m / mass, mean = V * m / mass;
          Real jmin = std::numeric_limits<Real>::max(), jmax = 0, elastic = 0;
          for (const auto& K : ball.m_cells)
          {
            const Tensor F = K.deformation(X);
            const Real J = F.determinant();
            if (!(J > 0))
              Alert::Exception() << "Invalid solid endpoint." << Alert::Raise;
            jmin = std::min(jmin, J);
            jmax = std::max(jmax, J);
            elastic += K.volume *
              ((F.squaredNorm() - 3) / 2 - std::log(J) +
                ball.m_bulk * (J - 1) * (J - 1) * (1 + 1 / J) / 4);
          }
          // Reflect the second mass moment across y = 0. For an ellipsoid the
          // two largest eigenvalues scale like the squared equatorial radii.
          Tensor covariance = Tensor::Zero();
          for (Index j = 0; j < X.cols(); ++j)
          {
            Vec a = X.col(j) - centre;
            a.y() = X(1, j);
            covariance += m[j] * a * a.transpose();
          }
          covariance(0, 1) = covariance(1, 0) = covariance(1, 2) = covariance(2, 1) = 0;
          const Vec eigen =
            Eigen::SelfAdjointEigenSolver<Tensor>(covariance).eigenvalues();
          const Real stretch =
            std::sqrt(eigen[2] * 3 / ball.m_X.colwise().squaredNorm().dot(m));
          const Real equivalent = std::pow(eigen[2] * eigen[1], 0.25) *
            std::sqrt(3 / ball.m_X.colwise().squaredNorm().dot(m));
          // Direction and anisotropy of the major axis in side view.
          const Real off = 2 * covariance(0, 2);
          const Real spread = covariance(0, 0) - covariance(2, 2);
          const Real attack = std::atan2(off, spread) * 90 / std::numbers::pi_v<Real>;
          const Real aspect =
            std::hypot(off, spread) / (covariance(0, 0) + covariance(2, 2));
          const Real kinetic = V.colwise().squaredNorm().dot(m) / 2;
          const Real fluid = pool.kinetic(pool.velocity);
          const Real closure = kinetic + elastic + ball.m_selfEnergy + fluid - initial +
            diss + diff + pressure + transient - cap - grav - drive - remap;
          const Vec dp = V * m + pool.velocity * pool.mass - start - external;
          if (!std::isfinite(closure) || !dp.allFinite())
            Alert::Exception() << "Nonfinite entry balance." << Alert::Raise;
          out << step << ',' << (time / 1000.) * 1.e-6 << ',' << radius * centre.x()
              << ',' << radius * centre.z() << ',' << wave * mean.x() << ','
              << wave * mean.z() << ',' << radius * X.row(2).minCoeff() << ','
              << pool.area * radius * radius << ',' << pool.width * radius * radius << ','
              << pool.depth * radius << ',' << equivalent << ',' << stretch << ',' << jmin
              << ',' << jmax << ',' << pool.mass.sum() / rho * radius * radius * radius
              << ',' << pool.minimum * radius * radius * radius << ',' << pool.wet.size()
              << ',' << pool.fits << ','
              << wave * pool.velocity.colwise().norm().maxCoeff() << ',' << iterations
              << ',' << steps << ',' << defect * wave << ',' << work * energy << ','
              << impulse.x() * momentum << ',' << impulse.z() * momentum << ','
              << kinetic * energy << ',' << elastic * energy << ',' << fluid * energy
              << ',' << diss * energy << ',' << diff * energy << ',' << pressure * energy
              << ',' << transient * energy << ',' << cap * energy << ',' << grav * energy
              << ',' << drive * energy << ',' << raw * energy << ',' << remap * energy
              << ',' << closure * energy << ',' << dp.x() * momentum << ','
              << dp.z() * momentum << ','
              << std::chrono::duration<Real>(std::chrono::steady_clock::now() - begin)
                   .count()
              << ',' << pool.scale << ',' << pool.shift * radius << ',' << attack << ','
              << aspect << ',' << ball.m_selfEnergy * energy << ',' << peak * energy
              << ',' << pool.unresolved * rho * density * std::pow(radius, 4)
              << std::endl;
          if (time % cadence == 0)
          {
            positions.write(
              reinterpret_cast<const char*>(X.data()), X.size() * sizeof(Real));
            if (shot)
            {
              Vector principal(body.cells.size());
              for (Index i = 0; i < body.cells.size(); ++i)
              {
                const Tensor F = ball.m_cells[i].deformation(X);
                principal[i] =
                  std::sqrt(Eigen::SelfAdjointEigenSolver<Tensor>(F.transpose() * F)
                              .eigenvalues()
                              .maxCoeff());
              }
              pool.save(step, V, principal);
            }
          }
          if (!out || !positions)
            Alert::Exception() << "History write failed." << Alert::Raise;
          if (time == duration)
            break;
          const Index ticks = std::min({dt, duration - time, cadence - time % cadence});
          const Real delta = (ticks / 1000.) * 1.e-6 * wave / radius;
          Impact water(pool, delta, option == "p0");
          Field U = V, Y = X, W = V;
          Vector lambda = Vector::Zero(pool.trace.size());
          Real loss = 0;
          iterations = 0;
          steps = 1;
          // A free vertical degree of freedom adds a rank-one compliance.
          if (fixed || rigid)
          {
            if (rigid)
              U.row(2).array() -= gravity * delta / 2;
            if (lambda.size())
            {
              Field A = water.mobility;
              if (rigid)
              {
                Vector z(lambda.size());
                for (Index j = 0; j < lambda.size(); ++j)
                  z[j] = pool.trace[j].normal.z();
                A += z * z.transpose() / (2 * mass);
              }
              lambda = Impact::compress(A, water.residual(U, lambda));
              if (rigid)
              {
                U.row(2).array() +=
                  water.force(lambda, V.cols()).row(2).sum() / (2 * mass);
              }
            }
            W = 2 * U - V;
            Y = X + delta * U;
          }
          else
          {
            const Index n = lambda.size();
            constexpr Index depth = 18, limit = 96;
            constexpr Real tolerance = 1.e-8; // Absolute speed in shear-wave units.
            Field residuals(n, depth), updates(n, depth);
            Vector last, previous;
            steps = (ticks + substep - 1) / substep;
            const Field A = water.combined(ball.m_inverse);
            if (n)
              lambda = Impact::compress(A, water.residual(V, lambda));
            while (true)
            {
              ++iterations;
              Field load = water.force(lambda, V.cols());
              for (Index j = 0; j < 3; ++j)
                load.row(j).array() *= ball.m_inverse[j].transpose().array() / delta;
              load.row(2).array() -= gravity;
              W = V;
              Y = X;
              loss = 0;
              peak = 0;
              U.setZero();
              for (Index j = 0; j < steps; ++j)
              {
                Field stage;
                Index count;
                Real change;
                if (!ball.advance(Y, W, load, delta / steps, loss, count, change, stage))
                  Alert::Exception() << "Material iteration failed." << Alert::Raise;
                peak = std::max(peak, ball.m_selfEnergy);
                for (const auto& K : ball.m_cells)
                {
                  if (!(K.deformation(Y).determinant() > 0))
                    Alert::Exception() << "Invalid solid substep." << Alert::Raise;
                }
                checkSkin(body, Y);
                U += stage / steps;
              }
              const Vector r = water.residual(U, lambda);
              if (!r.allFinite())
                Alert::Exception() << "Nonfinite slip residual." << Alert::Raise;
              Real error = 0;
              for (Index i = 0; i < n; ++i)
                error = std::max(error, Impact::violation(r[i], lambda[i]));
              if (error <= tolerance)
                break;
              if (iterations >= limit)
                Alert::Exception() << "Slip residual " << r.norm() << Alert::Raise;
              const Vector correction = Impact::compress(A, r + A * lambda) - lambda;
              const Vector update = lambda + correction;
              lambda = update;
              // Minimize the preconditioned interface residual over recent
              // impulse differences. Each evaluation restarts the entire step.
              if (iterations > 1)
              {
                const Index slot = (iterations - 2) % depth,
                            count = std::min(depth, iterations - 1);
                residuals.col(slot) = correction - last;
                updates.col(slot) = update - previous;
                const Vector weights =
                  residuals.leftCols(count).colPivHouseholderQr().solve(correction);
                lambda -= updates.leftCols(count) * weights;
              }
              // Keep a newly open node unloaded. Discard extrapolation
              // at any node where it would produce tension.
              for (Index i = 0; i < n; ++i)
              {
                if (update[i] >= 0 || lambda[i] > 0)
                  lambda[i] = std::min(Real(0), update[i]);
              }
              last = correction;
              previous = update;
            }
          }
          water.apply(lambda, U);
          defect = water.mismatch;
          work = water.work;
          const Vec force = water.force(lambda, V.cols()).rowwise().sum();
          impulse += force;
          external += water.support;
          external.z() -= gravity * delta * pool.mass.sum();
          grav += water.weight;
          if (fixed)
          {
            external -= force;
            drive -= force.dot(U.col(0));
          }
          else
          {
            external.z() -= gravity * delta * mass;
            grav -= gravity * delta * U.row(2).dot(m);
            if (rigid)
              external.x() -= force.x();
          }
          cap += water.capillary;
          diss += loss;
          diff += water.diffusion;
          pressure += water.pressure;
          transient += water.transient;
          X = Y;
          V = W;
          pool.move(X, delta, option == "flux");
          raw += pool.raw;
          remap += pool.transfer;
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
    const StringView option = argc == 12 ? argv[11] : "";
    if ((argc != 11 && argc != 12) ||
      (!option.empty() && option != "p0" && option != "flux"))
    {
      Alert::Exception() << "Expected mesh mode pitch dt_us end_us speed film_mm gap_mm "
                            "viscosity substep_us [p0|flux]."
                         << Alert::Raise;
    }
    const auto h = std::stod(argv[3]), speed = std::stod(argv[6]);
    const auto ticks = [](const char* s) {
      const auto value = std::stod(s);
      return value > 0 ? static_cast<Index>(std::llround(1000 * value)) : Index(0);
    };
    const auto dt = ticks(argv[4]), substep = ticks(argv[10]);
    if (!(h > 0 && dt && substep && speed >= 0))
    {
      Alert::Exception()
        << "Expected positive pitch and time steps and nonnegative speed."
        << Alert::Raise;
    }
    MMG::Mesh mesh;
    mesh.load(argv[1], IO::FileFormat::MEDIT);
    FreeSurface::Ball ball(mesh, true, 0, 64, std::stod(argv[9]), 6);
    FreeSurface::Entry::run(ball, argv[2], h, dt, ticks(argv[5]), speed,
      std::stod(argv[7]) * 0.001 / FreeSurface::radius,
      std::stod(argv[8]) * 0.001 / FreeSurface::radius, substep, option);
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}
