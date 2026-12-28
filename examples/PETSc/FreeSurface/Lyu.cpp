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
 * shear limit. Append dense to check the original small-domain projection.
 */
#include "Impact.h"
#include <chrono>
#include <iomanip>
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

    public:
      static void run(Real speed, Real angle, Real h, Real hz, Real layer, Real length,
        Real width, Real us, Real end, Real spin, Real friction, bool dense)
      {
        const auto begin = std::chrono::steady_clock::now();
        const Real radians = angle * std::numbers::pi_v<Real> / 180;
        Vec X(0, 0, 1), U = speed / wave * Vec(std::cos(radians), 0, -std::sin(radians));
        const Vec initial = U;
        Real omega = spin * speed / wave;
        const Real unit = kg * wave / mass;
        Basin pool(h, Vec(-width, 0, -width), Vec(length + width, width, width), 0, false,
          length, hz, layer);
        // Keep the original rigid grading and solver on the short control.
        if (dense)
          pool.corridor = 0;
        pool.height = false;
        Vec impulse = Vec::Zero(), drag = Vec::Zero();
        Real normal = 0;
        std::ofstream out("history.csv");
        out << "step,time,x,z,vx,vz,omega,ix,iz,tx,tz,normal,wet,penetration,defect,"
               "volume,nodes,cells,fits,qmin,wall,closure\n"
            << std::setprecision(16);
        const Real volume = radius * radius * radius / rho;
        Optional<Real> exitTime;
        // Allow one more 10 kHz frame to detect continuing spray load.
        constexpr Real frame = 100;
        for (Index k = 0;; ++k)
        {
          const Real time = k * us;
          const Vec balance =
            kg * (wave * (U - initial) + time * 1.e-6 * 9.81 * Vec::UnitZ());
          const Real closure = std::hypot(
            balance.x() - impulse.x() * unit, balance.z() - impulse.z() * unit);
          out << k << ',' << time * 1.e-6 << ',' << radius * X.x() << ','
              << radius * X.z() << ',' << wave * U.x() << ',' << wave * U.z() << ','
              << omega * wave / radius << ',' << impulse.x() * unit << ','
              << impulse.z() * unit << ',' << drag.x() * unit << ',' << drag.z() * unit
              << ',' << normal * unit << ',' << 2 * pool.contactArea * radius * radius
              << ',' << pool.penetration * radius << ',' << pool.defect << ','
              << 2 * pool.mass.sum() * volume << ',' << pool.x.size() << ','
              << pool.wet.size() << ',' << pool.fits << ',' << pool.quality << ','
              << std::chrono::duration<Real>(std::chrono::steady_clock::now() - begin)
                   .count()
              << ',' << closure << std::endl;
          if (!out || !U.allFinite() || !X.allFinite() || !std::isfinite(omega))
            Alert::Exception() << "Invalid steel trajectory." << Alert::Raise;
          if (X.z() >= 1 && U.z() > 0 && !exitTime)
            exitTime = time;
          if (exitTime && time >= *exitTime + frame)
          {
            std::cout << "exit" << std::endl;
            break;
          }
          if (X.x() + 1 >= length || X.z() - 2 <= -width || time >= end)
          {
            std::cout << "limit" << std::endl;
            break;
          }
          const Real dt = us * 1.e-6 * wave / radius;
          U.z() -= gravity * dt / 2;
          Field velocity(3, 1);
          velocity.col(0) = U;
          Vector loads;
          std::vector<Tri> before;
          if (friction > 0)
            before = pool.surface;
          Impact water(pool, dt);
          water.reactions = &loads;
          impulse += water.solve(X, velocity, 1 / mass, false);
          normal += loads.sum();
          U = velocity.col(0);
          X += dt * U;
          if (friction > 0)
          {
            const Vec change = shearStep(pool, before, loads, friction, U, omega);
            impulse += change;
            drag += change;
          }
          U.z() -= gravity * dt / 2;
        }
      }
  };
}

int main(int argc, char** argv)
{
  using namespace Rodin;
  try
  {
    if (argc != 12 && !(argc == 13 && StringView(argv[12]) == "dense"))
    {
      Alert::Exception()
        << "Expected v angle h hz layer reach width dt_us end_us spin ratio [dense]."
        << Alert::Raise;
    }
    std::array<Real, 11> a;
    for (Index i = 0; i < a.size(); ++i)
    {
      a[i] = std::stod(argv[i + 1]);
      if (!std::isfinite(a[i]) || (i < 9 && a[i] <= 0))
        Alert::Exception() << "Invalid steel input." << Alert::Raise;
    }
    if (a[1] >= 90 || a[5] <= 1 || a[6] <= 2 || a[10] < 0)
      Alert::Exception() << "Invalid incidence, box or shear." << Alert::Raise;
    FreeSurface::Steel::run(
      a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7], a[8], a[9], a[10], argc == 13);
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}
