/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "WetPatch.h"
#include <iomanip>
#include <numeric>
#include <queue>

namespace FreeSurface
{
  WetPatch::WetPatch(Basin& pool, const Field& start, Real dt, Suction rule)
    : m_pool(pool),
      m_rule(rule),
      m_step(dt),
      m_round(0),
      m_unilateral(false)
  {
    constexpr Real limit = 99000 / shear; // Atmospheric minus vapour pressure at 20 C.
    const auto& x = pool.x;
    pool.trace.clear();
    pool.mortar(x, x, start, 1, Basin::Gap::Touch);
    for (const Trace& a : pool.trace)
    {
      const auto& f = a.water;
      const Real area = (x[f[1]] - x[f[0]]).cross(x[f[2]] - x[f[0]]).norm() / 2;
      const auto it = std::ranges::find_if(
        m_rows, [&](const Row& row) { return a.coincides(row.trace); });
      const Index i = it - m_rows.begin();
      if (it == m_rows.end())
        m_rows.push_back({a, 0, 0});
      m_owner.emplace(f, i);
      m_rows[i].area += area;
      m_rows[i].lower = -limit * dt * m_rows[i].area;
    }
    m_active.resize(m_rows.size());
    std::iota(m_active.begin(), m_active.end(), 0);
  }

  void WetPatch::seed() const
  {
    for (Index i : m_active)
      m_pool.trace.push_back(m_rows[i].trace);
  }

  bool WetPatch::release(const Vector& lambda)
  {
    const auto& pool = m_pool;
    const auto& faces = pool.surface;
    IndexSet pulling, compressed, exposed, reached;
    IndexMap<Real> remaining;
    Real wet = 0, tensile = 0, enclosed = 0, capped = 0, mixed = 0;
    Vec pull = Vec::Zero(), interior = Vec::Zero();
    for (const auto& row : m_rows)
      wet += row.area;
    for (Index i = 0; i < size(); ++i)
    {
      if (lambda[i] < 0)
        pulling.insert(m_active[i]);
    }
    for (Index i = size(); i < pool.trace.size(); ++i)
    {
      const auto it = m_owner.find(pool.trace[i].water);
      if (lambda[i] > 0 && it != m_owner.end())
        compressed.insert(it->second);
    }
    if (!pulling.empty())
    {
      using Edge = std::array<Index, 2>;
      UnorderedMap<Edge, Index> boundary;
      std::vector<std::vector<std::pair<Index, Real>>> adjacent(faces.size());
      std::vector<bool> blocked(faces.size()), visited(faces.size());
      std::vector<bool> travelling(faces.size());
      for (Index i = 0; i < faces.size(); ++i)
      {
        const auto it = m_owner.find(faces[i]);
        if (it == m_owner.end())
          continue;
        const Index k = it->second;
        travelling[i] = pulling.count(k) || m_released.count(k);
        blocked[i] = compressed.count(k) && !travelling[i];
      }
      // Only travel under separating wet faces costs time. Distances
      // pass through edge midpoints on the deformed water surface.
      const auto length = [&](Index i, Edge e) -> Real {
        if (!pool.air || !travelling[i])
          return 0;
        const auto& f = faces[i];
        const auto& x = pool.x;
        const Vec centre = (x[f[0]] + x[f[1]] + x[f[2]]) / 3;
        return (centre - (x[e[0]] + x[e[1]]) / 2).norm();
      };
      using Event = std::pair<Real, Index>;
      std::priority_queue<Event, std::vector<Event>, std::greater<Event>> queue;
      Vector distance = Vector::Constant(faces.size(), std::numeric_limits<Real>::infinity());
      const auto offer = [&](Index i, Real value) {
        if (!blocked[i] && value < distance[i])
        {
          distance[i] = value;
          queue.emplace(value, i);
        }
      };
      IndexVector stack;
      for (Index i = 0; i < faces.size(); ++i)
      {
        const auto& f = faces[i];
        for (Index j = 0; j < 3; ++j)
        {
          const Index a = f[j], b = f[(j + 1) % 3];
          const Edge e{std::min(a, b), std::max(a, b)};
          auto [other, fresh] = boundary.emplace(e, i);
          if (!fresh)
          {
            const Real cost = length(i, e) + length(other->second, e);
            adjacent[i].emplace_back(other->second, cost);
            adjacent[other->second].emplace_back(i, cost);
            boundary.erase(other);
          }
        }
      }
      for (const auto& [e, i] : boundary)
      {
        if (pool.x[e[0]].y() != 0 || pool.x[e[1]].y() != 0)
        {
          stack.push_back(i);
          if (pool.air)
            offer(i, length(i, e));
        }
      }
      while (!stack.empty())
      {
        const Index i = stack.back();
        stack.pop_back();
        if (visited[i] || blocked[i])
          continue;
        visited[i] = true;
        const auto it = m_owner.find(faces[i]);
        if (it != m_owner.end() && pulling.count(it->second))
          exposed.insert(it->second);
        if (pool.air && travelling[i])
        {
          // Carry subcell progress only on paths still open to air.
          const auto old = pool.air->remaining.find(i);
          if (old != pool.air->remaining.end())
            offer(i, old->second);
        }
        for (const auto& arc : adjacent[i])
        {
          if (!visited[arc.first])
            stack.push_back(arc.first);
        }
      }
      if (pool.air)
      {
        const Real advance = pool.air->speed * m_step;
        while (!queue.empty())
        {
          const auto [value, i] = queue.top();
          queue.pop();
          if (value > distance[i])
            continue;
          for (const auto& [j, cost] : adjacent[i])
            offer(j, value + cost);
          if (!travelling[i])
            continue;
          remaining.emplace(i, std::max(Real(0), value - advance));
          const Index k = m_owner.at(faces[i]);
          if (value <= advance && pulling.count(k))
            reached.insert(k);
        }
      }
      else
        reached = exposed;
    }
    for (Index i = 0; i < size(); ++i)
    {
      if (lambda[i] >= 0)
        continue;
      const Index k = m_active[i];
      const Row& row = m_rows[k];
      const Vec value = -lambda[i] * row.trace.normal;
      tensile += row.area;
      pull += value;
      if (lambda[i] == row.lower)
        capped += row.area;
      if (compressed.count(k))
        mixed += row.area;
      if (!exposed.count(k))
      {
        enclosed += row.area;
        interior += value;
      }
    }
    constexpr Real area = radius * radius;
    const Real unit = shear * area * radius / wave;
    std::ofstream out("suction.csv", std::ios::app);
    if (!pool.interval && !m_round)
    {
      out << "step,round,rows,active,pulling,exposed,wet,tensile,enclosed,capped,"
             "mixed,ix,iz,innerX,innerZ,reached\n";
    }
    out << std::setprecision(16) << pool.interval + 1 << ',' << m_round++ << ','
        << m_rows.size() << ',' << size() << ',' << pulling.size() << ','
        << exposed.size() << ',' << wet * area << ',' << tensile * area << ','
        << enclosed * area << ',' << capped * area << ',' << mixed * area << ','
        << pull.x() * unit << ',' << pull.z() * unit << ',' << interior.x() * unit
        << ',' << interior.z() * unit << ',' << reached.size() << std::endl;
    if (!out)
      Alert::Exception() << "Cannot record opening contacts." << Alert::Raise;
    // Even inactive rows change the order in which the geometric cuts
    // are found. Recover the exact unilateral trajectory at zero pull.
    m_unilateral = m_rule == Suction::Probe || (size() && pulling.empty());
    if (m_unilateral || m_rule == Suction::Bound || reached.empty())
    {
      // All trial solves use the same incoming front and travel allowance.
      if (m_pool.air && m_rule == Suction::Sealed)
        m_pool.air->remaining = std::move(remaining);
      return m_unilateral;
    }
    m_released.insert(reached.begin(), reached.end());
    std::erase_if(m_active, [&](Index k) { return reached.count(k); });
    return true;
  }
}
