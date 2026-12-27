/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#include "Traction.h"
#include <iomanip>

namespace FreeSurface
{
  namespace
  {
    // One column of the transpose of the relative velocity trace, applied
    // to the unit slip. Vertices of the two domains have disjoint numbers.
    struct Contribution
    {
      Index witness;
      Vec direction;
    };
    struct Witness
    {
      Real speed, requested, fraction = 1;
    };
  }

  Vec Traction::apply(Basin& pool, const std::vector<Tri>& faces, const Vector& normal,
    const Vector& mass, const std::array<Vector, 3>& inverse, Field& velocity,
    Real step) const
  {
    const auto& X = pool.end;
    const Index n = mass.size();
    if (normal.size() != pool.trace.size() || faces.size() != pool.surface.size())
      Alert::Exception() << "Lost traction correspondence." << Alert::Raise;
    UnorderedMap<Tri, Index> face;
    for (Index i = 0; i < faces.size(); ++i)
      face[faces[i]] = i;
    Vector total = Vector::Zero(faces.size());
    for (Index i = 0; i < pool.trace.size(); ++i)
      total[face.at(pool.trace[i].water)] += normal[i];

    std::vector<Witness> cuts;
    IndexMap<std::vector<Contribution>> stencil;
    // Transport may leave a component on a fixed plane. Take the trace
    // on exactly the free components used by the impulse transpose.
    auto freeWater = [&](Index v, Vec u) -> Vec {
      for (Index d = 0; d < 3; ++d)
      {
        if (pool.fixed(v, d))
          u[d] = 0;
      }
      return u;
    };
    auto freeSolid = [&](Index v, Vec u) -> Vec {
      for (Index d = 0; d < 3; ++d)
      {
        if (inverse[d][v] == 0)
          u[d] = 0;
      }
      return u;
    };
    for (Index i = 0; i < pool.trace.size(); ++i)
    {
      if (!(normal[i] > 0))
        continue;
      const Trace& a = pool.trace[i];
      const Index k = face.at(a.water);
      const auto& t = pool.surface[k];
      const Real area =
        (pool.x[t[1]] - pool.x[t[0]]).cross(pool.x[t[2]] - pool.x[t[0]]).norm() / 2;
      Vec r = Vec::Zero(), s = Vec::Zero(), offset = Vec::Zero();
      for (Index j = 0; j < 3; ++j)
      {
        const Index v = a.face[j];
        r += X.col(v) / 3;
        offset += a.hat[j] * pool.x[t[j]] - a.weight[j] * X.col(v);
        s += a.hat[j] * freeWater(t[j], pool.velocity.col(t[j])) -
          a.weight[j] * freeSolid(v, velocity.col(v));
      }

      // Evaluate both velocities at the water witness. Extend only the
      // solid triangle's fitted y rotation over the offset. Its transpose
      // adds a zero-resultant couple so both impulses have the same arm.
      const Vec arm = Vec::UnitY().cross(offset);
      Vec lever[3];
      Real inertia = 0, spin = 0;
      for (Index j = 0; j < 3; ++j)
      {
        const Index v = a.face[j];
        lever[j] = Vec::UnitY().cross(Vec(X.col(v)) - r);
        inertia += lever[j].squaredNorm();
        spin += lever[j].dot(velocity.col(v));
      }
      if (!(inertia > 0))
        Alert::Exception() << "Degenerate traction face." << Alert::Raise;
      s -= (spin / inertia) * arm;
      s -= s.dot(a.normal) * a.normal;
      const Real speed = s.norm();
      if (speed == 0)
        continue;
      const Vec unit = s / speed;
      const Real share = area * normal[i] / total[k];
      const Real request =
        proportional * normal[i] + quadratic * rho * speed * speed * share * step / 2;
      const Index w = cuts.size();
      cuts.push_back({speed, request});
      for (Index j = 0; j < 3; ++j)
      {
        stencil[n + t[j]].push_back({w, freeWater(t[j], a.hat[j] * unit)});
        stencil[a.face[j]].push_back({w,
          freeSolid(
            a.face[j], -a.weight[j] * unit - lever[j] * (arm.dot(unit) / inertia))});
      }
    }

    auto mobility = [&](Index v) -> Vec {
      if (v < n)
        return {inverse[0][v], inverse[1][v], inverse[2][v]};
      Vec diagonal = Vec::Constant(1 / pool.mass[v - n]);
      for (Index j = 0; j < 3; ++j)
      {
        if (pool.fixed(v - n, j))
          diagonal[j] = 0;
      }
      return diagonal;
    };

    // For each initial slip direction sum a conservative upper bound
    // on every positive reduction, node by node. Limit all contributors
    // together, so a neighbouring impulse cannot reverse that slip.
    Vector decrease = Vector::Zero(cuts.size());
    for (const auto& [v, list] : stencil)
    {
      const Vec d = mobility(v);
      for (const auto& a : list)
      {
        const Vec u = d.cwiseProduct(a.direction);
        for (const auto& b : list)
        {
          decrease[a.witness] +=
            std::max(Real(0), u.dot(b.direction)) * cuts[b.witness].requested;
        }
      }
    }
    for (const auto& [v, list] : stencil)
    {
      const Vec d = mobility(v);
      for (const auto& a : list)
      {
        const Real speed = cuts[a.witness].speed;
        if (decrease[a.witness] <= speed)
          continue;
        const Vec u = d.cwiseProduct(a.direction);
        for (const auto& b : list)
        {
          if (u.dot(b.direction) > 0)
          {
            auto& w = cuts[b.witness];
            w.fraction = std::min(w.fraction, speed / decrease[a.witness]);
          }
        }
      }
    }

    Vec force = Vec::Zero(), check = Vec::Zero(), torque = Vec::Zero();
    Real work = 0, applied = 0, request = 0, change = 0, turn = 0;
    Vector final = Vector::Zero(cuts.size());
    for (const auto& [v, list] : stencil)
    {
      Vec impulse = Vec::Zero();
      for (const auto& a : list)
      {
        const Witness& w = cuts[a.witness];
        impulse -= w.requested * w.fraction * a.direction;
      }
      const Vec dv = mobility(v).cwiseProduct(impulse);
      const Real m = v < n ? mass[v] : pool.mass[v - n];
      const Vec point = v < n ? Vec(X.col(v)) : pool.x[v - n];
      const Vec before = v < n ? Vec(velocity.col(v)) : Vec(pool.velocity.col(v - n));
      if (v < n)
      {
        velocity.col(v) += dv;
        force += m * dv;
        turn += point.cross(m * dv).y();
      }
      else
        pool.velocity.col(v - n) += dv;
      change += m * ((before + dv).squaredNorm() - before.squaredNorm()) / 2;
      check += m * dv;
      torque += point.cross(m * dv);
      for (const auto& a : list)
        final[a.witness] += a.direction.dot(before + dv);
    }
    Real minimum = 0;
    for (Index i = 0; i < cuts.size(); ++i)
    {
      const auto& w = cuts[i];
      request += w.requested;
      applied += w.requested * w.fraction;
      minimum = std::min(minimum, final[i]);
      work -= w.requested * w.fraction * (w.speed + final[i]) / 2;
    }
    const Real mismatch = std::hypot(check.x(), check.z());
    constexpr Real roundoff = 1.e-10;
    if (minimum < -roundoff || !(change <= roundoff) ||
      std::abs(change - work) > roundoff || mismatch > roundoff ||
      std::abs(torque.y()) > roundoff)
    {
      Alert::Exception() << "Unbalanced tangential step " << minimum << " energy "
                         << change << " work " << work << " momentum " << mismatch
                         << " torque " << torque.y() << Alert::Raise;
    }
    constexpr Real energy = shear * radius * radius * radius;
    const Real momentum = energy / wave;
    std::ofstream out("traction.csv", std::ios::app);
    if (pool.interval == 1)
    {
      out << "step,witnesses,requested,applied,ix,iz,turn,work,change,minSlip,balance,"
             "couple\n";
    }
    out << std::setprecision(16) << pool.interval << ',' << cuts.size() << ','
        << momentum * request << ',' << momentum * applied << ',' << momentum * force.x()
        << ',' << momentum * force.z() << ',' << momentum * radius * turn << ','
        << work * energy << ',' << change * energy << ',' << minimum * wave << ','
        << mismatch * momentum << ',' << torque.y() * momentum * radius << '\n';
    return force;
  }
}
