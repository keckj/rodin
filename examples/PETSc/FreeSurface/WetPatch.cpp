/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "WetPatch.h"
#include <iomanip>
#include <numeric>

namespace FreeSurface
{
  WetPatch::WetPatch(Basin& pool, const Field& start, Real dt, Suction rule)
    : m_pool(pool),
      m_rule(rule),
      m_round(0),
      m_unilateral(false)
  {
    constexpr Real limit = 99000 / shear; // Atmospheric minus vapour pressure at 20 C.
    const auto& x = pool.x;
    pool.trace.clear();
    if (pool.solid)
      pool.mortar(x, x, start, 1, Basin::Gap::Touch);
    else
      pool.check(x, Basin::Gap::Touch);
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
    IndexSet pulling, compressed, exposed;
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
      std::vector<IndexVector> adjacent(faces.size());
      std::vector<bool> visited(faces.size());
      IndexVector stack;
      for (Index i = 0; i < faces.size(); ++i)
      {
        const auto& f = faces[i];
        const auto it = m_owner.find(f);
        if (it != m_owner.end() && compressed.count(it->second) &&
          !pulling.count(it->second) && std::ranges::find(m_active, it->second) != m_active.end())
          visited[i] = true;
        for (Index j = 0; j < 3; ++j)
        {
          const Index a = f[j], b = f[(j + 1) % 3];
          const Edge e{std::min(a, b), std::max(a, b)};
          auto [other, fresh] = boundary.emplace(e, i);
          if (!fresh)
          {
            adjacent[i].push_back(other->second);
            adjacent[other->second].push_back(i);
            boundary.erase(other);
          }
        }
      }
      for (const auto& [e, i] : boundary)
      {
        if (pool.x[e[0]].y() != 0 || pool.x[e[1]].y() != 0)
          stack.push_back(i);
      }
      while (!stack.empty())
      {
        const Index i = stack.back();
        stack.pop_back();
        if (visited[i])
          continue;
        visited[i] = true;
        const auto it = m_owner.find(faces[i]);
        if (it != m_owner.end() && pulling.count(it->second))
          exposed.insert(it->second);
        for (Index j : adjacent[i])
        {
          if (!visited[j])
            stack.push_back(j);
        }
      }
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
             "mixed,ix,iz,innerX,innerZ\n";
    }
    out << std::setprecision(16) << pool.interval + 1 << ',' << m_round++ << ','
        << m_rows.size() << ',' << size() << ',' << pulling.size() << ','
        << exposed.size() << ',' << wet * area << ',' << tensile * area << ','
        << enclosed * area << ',' << capped * area << ',' << mixed * area << ','
        << pull.x() * unit << ',' << pull.z() * unit << ',' << interior.x() * unit
        << ',' << interior.z() * unit << std::endl;
    if (!out)
      Alert::Exception() << "Cannot record opening contacts." << Alert::Raise;
    // Even inactive rows change the order in which the geometric cuts
    // are found. Recover the exact unilateral trajectory at zero pull.
    m_unilateral = m_rule == Suction::Probe || (size() && pulling.empty());
    if (m_unilateral)
      return true;
    if (m_rule == Suction::Bound || exposed.empty())
      return false;
    std::erase_if(m_active, [&](Index k) { return exposed.count(k); });
    return true;
  }
}
