/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#include "S2/Power.h"
#include <Kokkos_Core.hpp>

namespace Entry
{
  /**
   * @brief Drive the original S2 study with saved displacement increments.
   *
   * ## Architecture
   *
   * The existing friend reads only. The study delegates projection and
   * accounting to Power. Sample the one-half fill contour after transport.
   */
  class Flood final : public Study
  {
    Power m_power;
    struct Point
    {
      Real t, x, z;
    };
    std::vector<Point> m_path;
    std::vector<Vec> m_positions;
    mutable std::ofstream m_surface{"surface.csv"}, m_area{"contact.csv"};
    mutable Real m_end = 0;
    mutable Index m_step = 0;
    Index m_stride;

    Point centre(Real t) const
    {
      auto b = std::lower_bound(
        m_path.begin() + 1, m_path.end(), t, [](auto p, Real u) { return p.t < u; });
      if (b == m_path.end())
        Alert::Exception() << "Missing imposed motion." << Alert::Raise;
      auto a = b - 1;
      Real f = (t - a->t) / (b->t - a->t);
      return {t, std::lerp(a->x, b->x, f), std::lerp(a->z, b->z, f)};
    }

    public:
      Flood(std::string path, Real u, Real h, Real extent, Index stride)
        : m_power("prescribed", "off", "both", "dual", u),
          m_stride(stride)
      {
        film = m_power.film;
        supported = m_power.supported;
        tension = m_power.tension;
        midpoint = m_power.midpoint;
        std::ifstream input(path);
        Point p;
        while (input >> p.t >> p.x >> p.z)
          m_path.push_back(p);
        if (m_path.size() < 2)
          Alert::Exception() << "Missing saved path." << Alert::Raise;
        // Use S3 chart coordinates solely to locate the observed edges.
        auto y = grid(0, 2.4, h, 1.16, 1.6);
        for (Real r : grid(1, extent, 2 * h, 1.16, 1))
        {
          for (Real b : y)
          {
            for (int i = 1 - int(y.size()); i < int(y.size()); ++i)
            {
              m_positions.push_back(
                position(Vec(std::copysign(y[std::abs(i)], i), b, r)));
            }
          }
        }
        m_surface << "t,x,y,z\n" << std::setprecision(12);
        m_area << "t,wet,area,film,rim,wake,frontA,rearA,bellyA,dx,dz\n"
               << std::setprecision(15);
      }
      Vec translation(Real t, Real dt, Vec) const override
      {
        m_end = t + dt;
        auto a = centre(t), b = centre(m_end);
        return Vec((b.x - a.x) / dt, 0, (b.z - a.z) / dt);
      }
      Index project(Water& water, Vec& v, Real z) override
      {
        if (water.m_inverse || water.m_nodes.size() != m_positions.size())
          Alert::Exception() << "Expected prescribed S3 geometry." << Alert::Raise;
        return m_power.project(water, v, z);
      }
      Real record(std::ostream& out, Water& s, Vec start, Vec end, Real fluid,
        Real mixing) const override
      {
        Real result = m_power.record(out, s, start, end, fluid, mixing);
        ++m_step;
        if (m_step % m_stride)
          return result;
        Real wet = 0, loaded = 0, filmArea = 0;
        std::array<Real, 3> area{};
        for (auto i : s.m_skin)
        {
          const auto& a = s.m_nodes[i];
          Real weight = 2 * a.wall.norm();
          wet += weight * a.water / a.volume;
          if (a.film)
            filmArea += weight;
          if (s.m_pressure[i] > 0 || (a.film && !a.impulse.isZero(0)))
          {
            loaded += weight;
            Index d;
            a.wall.cwiseAbs().maxCoeff(&d);
            area[d == 0 ? (a.wall.x() > 0 ? 0 : 1) : 2] += weight;
          }
        }
        Real z = 1 + centre(m_end).z;
        Real rim = 0, wake = 0;
        auto c = [&](Index i) { return s.m_nodes[i].water / s.m_nodes[i].volume; };
        for (const auto& e : s.m_edges)
        {
          Real a = c(e.i), b = c(e.j);
          if ((a < .5) == (b < .5))
            continue;
          Real f = (.5 - a) / (b - a);
          Vec p = (1 - f) * m_positions[e.i] + f * m_positions[e.j];
          if (std::abs(p.x()) >= 2 || p.y() >= 1.6)
            continue;
          p.z() += z;
          if (p.x() >= 0)
            rim = std::max(rim, p.z());
          else
            wake = std::min(wake, p.z());
          m_surface << m_end << ',' << p.x() << ',' << p.y() << ',' << p.z() << '\n';
        }
        m_area << m_end << ',' << wet << ',' << loaded << ',' << filmArea << ',' << rim
               << ',' << wake;
        for (auto part : area)
          m_area << ',' << part;
        m_area << ',' << centre(m_end).x << ',' << z << std::endl;
        return result;
      }
  };
}

int main(int argc, char** argv)
{
  Kokkos::ScopeGuard guard(argc, argv);
  using namespace Rodin;
  Real u, h, width, duration, dt;
  Index stride;
  std::string path;
  if (!(std::cin >> path >> u >> h >> width >> duration >> dt >> stride))
    return 2;
  std::stringstream input;
  input << std::setprecision(17) << "prescribed 0.0035 " << u << " 0 0 " << h << ' '
        << 2 * h << ' ' << width << ' ' << duration << ' ' << dt << " 35 0";
  Entry::Flood study(path, u, h, width, stride);
  Entry::Water water;
  std::ifstream motion(path);
  Real time, x, z;
  if (!(motion >> time >> x >> z))
    return 2;
  water.run(input, std::cout, nullptr, z, &study);
}
