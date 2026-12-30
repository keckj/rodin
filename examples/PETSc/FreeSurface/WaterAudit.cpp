/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "WaterAudit.h"
#include <iomanip>

namespace FreeSurface
{
  namespace
  {
    constexpr Real volume = 2 * radius * radius * radius;
    constexpr Real kg = density * volume, joule = shear * volume;
    const Real momentum = wave * kg;

    // Integrate the area vector of the linearly moving triangle in unit time.
    Vec normal(const Tri& f, const Points& a, const Points& b)
    {
      const Vec u = a[f[1]] - a[f[0]], v = a[f[2]] - a[f[0]];
      const Vec r = b[f[1]] - b[f[0]], s = b[f[2]] - b[f[0]];
      return (u.cross(v) + (u + r).cross(v + s) + r.cross(s)) / 12;
    }

    // Above and below the still plane, fore and aft of the current centre.
    Index region(const Basin& water, const Vec& x)
    {
      return (x.x() < water.obstacle->x() ? 0 : 1) + (x.z() > 0 ? 2 : 0);
    }
  }

  WaterAudit::WaterAudit(Integer count, Index steps)
    : m_count(count),
      m_steps(steps),
      m_budget("budget.csv"),
      m_rim("rim.csv"),
      m_linear("crest.csv")
  {
    if (Index(std::abs(count)) >= steps)
      throw std::runtime_error("Need more time intervals than transfers.");
    m_linear << "step,active,signed_m3,absolute_m3,scale_m3\n" << std::setprecision(17);
    m_budget << "step,stage,mass,px,pz,energy,x,y,z,rear,nodes,tets,fits\n"
             << std::setprecision(17);
    m_rim << "step,stage,zone,sign,volume,px,pz,energy\n" << std::setprecision(17);
  }

  void WaterAudit::write(const Basin& water, const char* stage, const Points& points,
    const Vector& mass, const Field& velocity)
  {
    const Vec impulse = momentum * (velocity * mass);
    const Real energy = joule * velocity.colwise().squaredNorm().dot(mass) / 2;
    Vec top = points.front();
    Real rear = water.low.z();
    for (const auto& x : points)
    {
      if (x.z() > top.z())
        top = x;
      if (x.x() < water.obstacle->x())
        rear = std::max(rear, x.z());
    }
    m_budget << m_step << ',' << stage << ',' << kg * mass.sum() << ',' << impulse.x()
             << ',' << impulse.z() << ',' << energy << ',' << radius * top.x() << ','
             << radius * top.y() << ',' << radius * top.z() << ',' << radius * rear << ','
             << points.size() << ',' << water.wet.size() << ',' << water.fits << '\n';
  }

  void WaterAudit::record(const Basin& water, const char* stage)
  {
    write(water, stage, water.x, water.mass, water.velocity);
  }

  void WaterAudit::project(const Basin& water, Real dt, const Field& predictor,
    const Field& pressure, const Field& impulse, const Field& accepted)
  {
    m_step = water.interval + 1;
    record(water, "start");
    // Impulse dotted into the midpoint velocity gives the exact kinetic
    // change on each of the two fixed-mass velocity updates.
    const auto term = [&](const char* name, const Field& load, const Field& mid) {
      const Vec p = momentum * load.rowwise().sum();
      const Real work = joule * (load.array() * mid.array()).sum();
      m_budget << m_step << ',' << name << ",0," << p.x() << ',' << p.z() << ',' << work
               << ",0,0,0,0,0,0,0\n";
    };
    Field mid = (water.velocity + predictor) / 2;
    Field gravityLoad = Field::Zero(3, water.x.size());
    gravityLoad.row(2) = -water.g * dt * water.mass.transpose();
    term("gravity", gravityLoad, mid);
    term("explicit", (predictor - water.velocity) * water.mass.asDiagonal() - gravityLoad,
      mid);
    write(water, "predicted", water.x, water.mass, predictor);
    mid = (predictor + accepted) / 2;
    term("pressure", pressure, mid);
    // Compare the applied impulse against p^T D u in projection.csv
    // using the same final velocity, including all fixed components.
    term("pressureEnd", pressure, accepted);
    term("ball", impulse - pressure, mid);
    Field floor = Field::Zero(3, water.x.size()), side = floor;
    for (Index i = 0; i < water.x.size(); ++i)
    {
      for (Index j = 0; j < 3; ++j)
      {
        if (water.fixed(i, j))
        {
          (j == 2 ? floor : side)(j, i) =
            -water.mass[i] * predictor(j, i) - impulse(j, i);
        }
      }
    }
    term("floor", floor, mid);
    term("walls", side, mid);
    write(water, "projected", water.x, water.mass, accepted);
  }

  void WaterAudit::transport(
    const Basin& water, const Points& start, Real dt, const Field& crest)
  {
    // Check first variations vertex by vertex on the incoming mesh.
    // Keep absolute values before summing to prevent cancellation.
    Vector delta = Vector::Zero(start.size());
    Real scale = 0;
    for (const auto& f : water.surface)
    {
      const Vec area = (start[f[1]] - start[f[0]]).cross(start[f[2]] - start[f[0]]);
      for (Index i : f)
      {
        delta[i] += area.dot(crest.col(i)) / 6;
        scale += area.norm() * crest.col(i).norm() / 6;
      }
    }
    m_linear << water.interval << ','
             << (crest.colwise().squaredNorm().array() > 0).count() << ','
             << volume * delta.sum() << ',' << volume * delta.cwiseAbs().sum() << ','
             << volume * scale << '\n';
    m_previous = start;
    Points trial = water.x;
    for (Index i : water.mobile)
      trial[i] = start[i] + dt * water.velocity.col(i);
    shape(water, "material", trial);
    for (Index i : water.mobile)
      trial[i] = water.x[i] - crest.col(i);
    shape(water, "slide", trial);
    shape(water, "round", water.x);
  }

  void WaterAudit::shape(const Basin& water, const char* stage, const Points& points)
  {
    // Trial coordinates may invert elements. Signed lumping here describes
    // a geometric change at frozen velocity, before any ALE momentum flux.
    Vector mass = Vector::Zero(points.size());
    for (const auto& t : water.wet)
    {
      const Real w = rho * edges(points, t).determinant() / 24;
      for (Index i : t)
        mass[i] += w;
    }
    write(water, stage, points, mass, water.velocity);
    // Exact triangle integral of two linear traces, normal displacement
    // times the nodal specific quantity. Split by displacement vertex.
    using Sample = Math::FixedSizeMatrix<Real, 4, 1>;
    std::array<Sample, 8> values;
    for (auto& s : values)
      s.setZero();
    for (const auto& f : water.surface)
    {
      const Vec area = normal(f, m_previous, points);
      Tensor specific;
      for (Index k = 0; k < 3; ++k)
      {
        const Vec u = wave * water.velocity.col(f[k]);
        specific.col(k) << u.x(), u.z(), u.squaredNorm() / 2;
      }
      for (Index k = 0; k < 3; ++k)
      {
        const Index i = f[k];
        const Real dv = volume * (points[i] - m_previous[i]).dot(area) / 3;
        const Index zone = region(water, (points[i] + m_previous[i]) / 2);
        Sample& value = values[2 * zone + (dv > 0)];
        value[0] += dv;
        value.tail<3>() +=
          (density * rho * dv / 4) * (specific.rowwise().sum() + specific.col(k));
      }
    }
    for (Index i = 0; i < values.size(); ++i)
    {
      const auto& s = values[i];
      if (s[0] != 0)
      {
        m_rim << m_step << ',' << stage << ',' << i / 2 << ',' << (i % 2 ? 1 : -1) << ','
              << s[0] << ',' << s[1] << ',' << s[2] << ',' << s[3] << '\n';
      }
    }
    m_previous = points;
  }

  void WaterAudit::mix(const Basin& water, const Vector& loss)
  {
    std::array<Real, 4> bins{};
    for (Index i = 0; i < water.x.size(); ++i)
      bins[region(water, water.x[i])] += loss[i];
    for (Index i = 0; i < bins.size(); ++i)
      m_rim << m_step << ",mix," << i << ",-1,0,0,0," << -joule * bins[i] << '\n';
  }

  void WaterAudit::select(const Basin& water, IndexVector& patch) const
  {
    if (!m_count)
      return;
    patch.clear();
    const Index stride = std::abs(m_count) + 1;
    if (m_step == m_steps || m_step * stride / m_steps == (m_step - 1) * stride / m_steps)
      return;
    // Focus on the most deformed surface star within two radii of the ball.
    Real worst = std::numeric_limits<Real>::max();
    Index cell = 0;
    for (Index k = 0; k < water.wet.size(); ++k)
    {
      const auto& t = water.wet[k];
      if (std::ranges::none_of(t, [&](Index i) {
            return water.mobile.count(i) &&
              (water.x[i] - *water.obstacle).squaredNorm() <= 4;
          }))
        continue;
      const Tensor a = edges(water.x, t);
      const Real sum = 4 * a.squaredNorm() - a.rowwise().sum().squaredNorm();
      const Real ratio = a.determinant() / (sum * std::sqrt(sum));
      if (ratio < worst)
      {
        cell = k;
        worst = ratio;
      }
    }
    if (worst == std::numeric_limits<Real>::max())
      throw std::runtime_error("No local patch at scheduled remesh.");
    patch.push_back(cell);
  }
}
