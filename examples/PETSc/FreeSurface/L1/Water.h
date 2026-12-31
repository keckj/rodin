/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_L1_WATER_H
#define RODIN_FREESURFACE_L1_WATER_H

#include "Line.h"
#include <Rodin/Alert/Exception.h>
#include <Rodin/Math/Vector.h>

#include <Eigen/Geometry>
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <sstream>

namespace Entry
{
  using Vec = Math::Vector3<Real>;
  constexpr Real pi = std::numbers::pi;
  constexpr Real rho = 1000; // kg/m^3
  constexpr Real gravity = 9.81; // m/s^2

  /// @returns The physical position for chart point @p q.
  inline Vec position(const Vec& q)
  {
    const Real f = 1 / (1 + (q.x() * q.x() + q.y() * q.y()) / 4);
    return q.z() * Vec(q.x() * f, q.y() * f, 1 - 2 * f);
  }

  /// @returns The increasing, graded chart nodes from @p start through @p last, starting with pitch @p h and growth @p rate after @p uniform.
  inline std::vector<Real> grid(Real start, Real last, Real h, Real rate, Real uniform)
  {
    std::vector<Real> x{start};
    while (x.back() < last)
    {
      x.push_back(x.back() + h);
      if (x.back() >= uniform)
        h *= rate;
    }
    return x;
  }

  struct Node
  {
    Real volume, water, depth, width;
    Vec wall, u, impulse;
    bool mirror;
    Real flat, out;
    bool film;
    bool spread;
    Real level;
  };

  /// Geometric horizontal transport of an undisturbed free surface.
  struct Face
  {
    std::array<Vec, 4> corners;

    /// @returns Immersed x projection at sphere elevation @p z.
    Real cut(Real z) const
    {
      Real result = 0;
      for (Index k = 0; k < 4; ++k)
      {
        const auto& a = corners[k];
        const auto& b = corners[(k + 1) % 4];
        const Real lo = std::min(a.z(), b.z()) + z, hi = std::max(a.z(), b.z()) + z;
        if (lo < 0)
          result -= (b.y() - a.y()) * (hi <= 0 ? lo + hi : lo * lo / (lo - hi)) / 2;
      }
      return result;
    }

    /// @returns Immersed z projection at sphere elevation @p z.
    Real vertical(Real z) const
    {
      const Vec centre = (corners[0] + corners[1] + corners[2] + corners[3]) / 4;
      Real result = 0;
      for (Index k = 0; k < 4; ++k)
      {
        const auto& a = corners[k];
        const auto& b = corners[(k + 1) % 4];
        std::array<Real, 3> levels{a.z() + z, b.z() + z, centre.z() + z};
        std::sort(levels.begin(), levels.end());
        const auto [low, mid, high] = levels;
        if (low >= 0)
          continue;
        // The clipped triangle at the odd vertex scales with the
        // product of the two intercepted edge fractions.
        Real fraction = 1;
        if (high > 0)
        {
          fraction = mid >= 0 ? low * low / ((mid - low) * (high - low))
                              : 1 - high * high / ((high - mid) * (high - low));
        }
        result += fraction * (a - centre).cross(b - centre).z() / 2;
      }
      return result;
    }
  };

  struct Edge
  {
    Index i, j;
    Vec area;
    Real stiffness, flux, coverage;
    Index axis;
    Face face;
    Vec antidiffusion;
  };

  struct Port
  {
    Index i;
    Vec area;
    Real flux, coverage;
    Face face;
  };

  struct Row
  {
    std::array<Index, 6> adjacent;
    std::array<Real, 6> k;
    Real diag, rhs, head;
    bool interior;
    Real lower;
  };

  /**
   * @brief Deforming boundary data in the translating frame.
   *
   * ## Architecture
   *
   * The shell supplies old metrics, end volumes, outward grid rates
   * on radial edges and wall velocity relative to translation.
   * Each trial returns a half-domain impulse at every wall support.
   */
  struct Boundary
  {
    std::vector<Real> capacity, swept;
    std::vector<Vec> speed, impulse;

    virtual ~Boundary() = default;

    /// @param axes Rodin line factors, in angular, angular, radial order.
    virtual void attach(const std::array<Line, 3>& axes) = 0;

    /**
     * @param nodes Water supports at step start.
     * @param rows Pressure coefficients.
     * @param edges Internal dual faces.
     * @param ports Outer dual faces.
     * @param dt Step in incident time units.
     */
    virtual void begin(std::vector<Node>& nodes, std::vector<Row>& rows,
      std::vector<Edge>& edges, std::vector<Port>& ports, Real dt) = 0;

    /// @returns True if the trial has converged. Otherwise supply new trial data.
    virtual bool update() = 0;

    /// @returns True for an instantaneous material velocity constraint after transport.
    virtual bool split() const = 0;

    /**
     * @param nodes Water supports with the initial attached set.
     * @param pressure Pressure impulses.
     * @param tension Allowable tensile impulse per unit area.
     * @param v Centre velocity before and after the film projection.
     */
    virtual void film(std::vector<Node>& nodes, const std::vector<Real>& pressure,
      Real tension, Vec& v) = 0;

    /**
     * @param header Write column names if true, accepted values otherwise.
     * @param out CSV history.
     */
    virtual void record(bool header, std::ostream& out) const = 0;
  };

  class Water;

  /// Optional prescribed motion, pressure operator and stage diagnostics.
  struct Study
  {
    bool film, midpoint, supported;
    Real tension;

    virtual ~Study() = default;

    /// @returns The prescribed centre speed on a step starting at @p time.
    virtual Vec translation(Real time, Real dt, Vec v) const = 0;

    /// @returns The solver sweep count after advancing pressure and recoil.
    virtual Index project(Water& water, Vec& v, Real z) = 0;

    /**
     * @brief Record the velocity constraint and energy split.
     * @param out Step history.
     * @param water Final water state.
     * @param start Centre velocity before film.
     * @param end Centre velocity after film.
     * @param fluid Film work on the water.
     * @param mixing Transport energy loss.
     * @returns Sum of wall impulse magnitudes, including reflection.
     */
    virtual Real record(std::ostream& out, Water& water, Vec start, Vec end, Real fluid,
      Real mixing) const = 0;
  };

  struct Budget
  {
    Real water, energy;
    Vec momentum;

    /**
     * @param dm Signed mass.
     * @param u Laboratory velocity.
     */
    void add(Real dm, const Vec& u)
    {
      water += dm;
      momentum += dm * u;
      energy += dm * u.squaredNorm() / 2;
    }
  };

  /**
   * @brief Pressure impulse with conservative nodal phase transport on a spherical shell.
   *
   * ## Architecture
   *
   * Tensor products of line forms give the lumped capacity and pressure
   * stiffness. Oriented dual areas close around each degree of freedom.
   * A pressure inequality enforces saturation. The plane of reflection
   * carries no normal flux. All internal ledgers are for half the domain.
   */
  class Water
  {
    Boundary* m_body;
    std::vector<Node> m_nodes;
    std::vector<Row> m_rows;
    std::vector<Edge> m_edges;
    std::vector<Port> m_ports;
    std::vector<Index> m_skin;
    std::vector<Real> m_pressure, m_mass;
    std::vector<Vec> m_momentum, m_frame;
    Real m_inverse, m_g, m_dt, m_cf, m_cavitation;
    bool m_still;
    Integer m_scheme;

    /// @returns The endpoint water integrals.
    Budget sum() const
    {
      Budget b{0, 0, Vec::Zero()};
      for (const auto& a : m_nodes)
        b.add(a.water, a.u);
      return b;
    }

    /**
     * @param h Angular pitch at first touch.
     * @param dr First radial spacing.
     * @param local Use grading around a small impact patch.
     * @param extent Minimum outer radius.
     */
    void mesh(Real h, Real dr, bool local, Real extent)
    {
      // Keep the wet front inside the uniform region in the short test.
      const Real patch = local ? .4 : 1.6;
      constexpr Real growth = 1.16; // Limit adjacent pitch ratios.
      const auto y = grid(0, 2.4, h, growth, patch);
      std::vector<Real> x;
      for (Index j = y.size() - 1; j > 0; --j)
        x.push_back(-y[j]);
      x.insert(x.end(), y.begin(), y.end());
      std::array<Line, 3> axis{Line(x), Line(y), Line(grid(1, extent, dr, growth, 1))};
      if (m_body)
        m_body->attach(axis);
      const Index plane = x.size() * y.size(), count = plane * axis[2].x.size();
      const std::array<Index, 3> stride{1, x.size(), plane};
      m_nodes.resize(count);
      m_rows.resize(count);
      m_pressure.resize(count);
      m_mass.resize(count);
      m_momentum.resize(count);
      m_frame.resize(count);
      for (Index i = 0; i < count; ++i)
      {
        const std::array<Index, 3> a{
          i % x.size(), (i / x.size()) % y.size(), i / plane};
        Vec q, lo, hi, w;
        for (Index d = 0; d < 3; ++d)
        {
          const auto& t = axis[d].x;
          Index j = a[d];
          q[d] = t[j];
          lo[d] = j == 0 ? t[j] : (t[j] + t[j - 1]) / 2;
          hi[d] = j + 1 == t.size() ? t[j] : (t[j] + t[j + 1]) / 2;
          w[d] = axis[d].mass[j];
          if (std::abs(w[d] - (hi[d] - lo[d])) > 1.e-12)
          {
            Alert::Exception()
              << "Line mass inconsistent with dual length." << Alert::Raise;
          }
        }
        const Vec centre = position((lo + hi) / 2);
        const Real f = q.z() / (1 + (q.x() * q.x() + q.y() * q.y()) / 4);
        const Real volume = w.prod() * f * f;
        Real width = 0;
        for (Index d = 0; d < 3; ++d)
        {
          Vec r = (lo + hi) / 2;
          r[d] = hi[d];
          Real z = position(r).z();
          r[d] = lo[d];
          width += std::abs(z - position(r).z());
        }
        Real depth = -1 - centre.z();
        if (m_scheme >= 3)
        {
          Real zmin = centre.z(), zmax = centre.z();
          for (Index k = 0; k < 8; ++k)
          {
            Vec r(lo);
            for (Index d = 0; d < 3; ++d)
            {
              if (k & (1 << d))
                r[d] = hi[d];
            }
            const Real level = position(r).z();
            zmin = std::min(zmin, level);
            zmax = std::max(zmax, level);
          }
          depth = -1 - (zmin + zmax) / 2;
          width = zmax - zmin;
        }
        // A one-cell ramp represents partial occupation of the nodal dual.
        Real c = std::clamp(.5 + depth / width, 0., 1.);
        m_nodes[i] = {volume, c * volume, depth, width, Vec::Zero(), Vec::Zero(),
          Vec::Zero(), a[1] == 0, c, 0, false, false, position(q).z()};
        for (Index d = 0; d < 3; ++d)
        {
          const Index e = (d + 1) % 3, l = (d + 2) % 3;
          for (Integer side : {-1, 1})
          {
            if (side < 0 && a[d] > 0)
              continue;
            Vec p = lo;
            p[d] = side > 0 ? hi[d] : lo[d];
            Vec b = p, c1 = p, t = p;
            b[e] = t[e] = hi[e];
            c1[l] = t[l] = hi[l];
            // The stereographic chart is left handed.
            const Vec area = side *
              (position(b) - position(c1)).cross(position(t) - position(p)) * (-.5);
            Face face{{position(p), position(c1), position(t), position(b)}};
            if (side < 0)
              std::swap(face.corners[1], face.corners[3]);
            if (side < 0 && d == 2)
            {
              m_nodes[i].wall = -area;
              m_skin.push_back(i);
            }
            else if (side < 0 || a[d] + 1 == axis[d].x.size())
            {
              if (!(d == 1 && side < 0))
                m_ports.push_back({i, area, 0, 0, face});
            }
            else
            {
              const Index j = i + stride[d];
              p[e] = q[e];
              p[l] = q[l];
              const Real scale = p.z() / (1 + (p.x() * p.x() + p.y() * p.y()) / 4);
              const Real k =
                axis[d].stiffness[a[d]] * w[e] * w[l] * (d == 2 ? scale * scale : 1);
              if (!(k > 0))
                Alert::Exception() << "Invalid tensor stiffness." << Alert::Raise;
              m_edges.push_back({i, j, area, k, 0, 0, d, face, Vec::Zero()});
              m_rows[i].adjacent[2 * d + 1] = j;
              m_rows[j].adjacent[2 * d] = i;
              m_rows[i].k[2 * d + 1] = m_rows[j].k[2 * d] = k;
              m_rows[i].diag += k;
              m_rows[j].diag += k;
            }
          }
        }
      }
      for (auto& port : m_ports)
      {
        // Ambient dynamic pressure one dual width outside the chart.
        m_rows[port.i].diag += port.area.squaredNorm() / m_nodes[port.i].volume;
      }
    }

    /// @returns Fluid fraction for outgoing flow from @p i toward @p j along @p d.
    Real trace(Index i, Index j, Index d) const
    {
      const auto& a = m_nodes[i];
      const Real c = std::clamp(a.water / a.volume, 0., 1.);
      if (!m_scheme ||
        (m_scheme >= 3 && m_scheme != 12 && m_scheme != 13 && m_scheme != 20 &&
          m_scheme != 24) ||
        c == 0 || c == 1)
        return c;
      const Index up = 2 * d + (i > j);
      const auto& row = m_rows[i];
      const auto& b = m_nodes[j];
      Real slope = 0;
      if (row.k[up] > 0)
      {
        const auto& k = m_nodes[row.adjacent[up]];
        slope = (b.water / b.volume - k.water / k.volume) / 2;
        if (m_scheme >= 12)
        {
          const Real l = c - k.water / k.volume, r = b.water / b.volume - c;
          slope = l * r > 0 ? l * r / (l + r) : 0;
        }
      }
      else if (d == 2 && m_scheme < 12)
      {
        slope = b.water / b.volume - c;
      }
      // Bounded reconstruction in a mixed cell. For the wetting
      // variation retain donor coverage on the inner boundary.
      if (m_scheme == 2 && a.wall.squaredNorm() > 0)
        return c;
      return std::clamp(c + slope, 0., std::min(1., 2 * c));
    }

    /**
     * @returns Correction to donor transport on @p face with projection @p sx,
     * upstream node @p a, fraction @p c and elevation @p z.
     */
    Real correction(const Face& face, Real sx, const Node& a, Real c, Real z,
      bool vertical = false) const
    {
      const Real h = a.flat;
      if (h <= 0 || h >= 1)
        return 0;
      const Real wet = vertical ? face.vertical(z) : face.cut(z);
      const bool retain = m_scheme == 4 && a.wall.squaredNorm() > 0;
      const Real s = c < h ? c / h : (c - h) / (1 - h);
      const Real f = retain ? s * s : s;
      return (c < h ? f * wet : wet + f * (sx - wet)) - c * sx;
    }

    /**
     * @param v Predicted body speed, updated by pressure.
     * @param z Body elevation in radii.
     * @returns Number of projected relaxation sweeps.
     */
    Index project(Vec& v, Real z)
    {
      const Index count = m_nodes.size();
      Vec recoil = Vec::Zero();
      for (Index i = 0; i < count; ++i)
      {
        auto& a = m_nodes[i];
        auto& row = m_rows[i];
        a.impulse.setZero();
        a.flat = std::clamp(.5 + (a.depth + 1 - z) / a.width, 0., 1.);
        a.out = 0;
        constexpr Real fullTolerance = 1.e-7;
        row.interior =
          (m_scheme == 5 || m_scheme == 7 || m_scheme == 8 || m_scheme == 9) &&
          a.water >= (1 - fullTolerance) * a.volume;
        row.lower = (m_scheme == 10 || m_scheme == 11 || m_scheme == 13 ||
                      m_scheme == 15 || m_scheme == 17 || m_scheme >= 18) &&
            a.water >= (1 - fullTolerance) * a.volume
          ? -m_cavitation * m_dt
          : 0;
        m_frame[i].setZero();
        row.rhs = (a.water - (m_body ? m_body->capacity[i] : a.volume)) / m_dt;
        // Put the hydrostatic head at the upper edge of each full dual.
        row.head = m_still ? m_g * m_dt * std::max(0., a.depth - a.width / 2) : 0;
      }
      for (Index i : m_skin)
        recoil += m_pressure[i] * m_nodes[i].wall;
      recoil.y() = 0;
      recoil *= m_inverse;
      for (auto& e : m_edges)
      {
        const Index i = e.i, j = e.j;
        auto& a = m_nodes[i];
        auto& b = m_nodes[j];
        const Real ci = a.water / a.volume, cj = b.water / b.volume;
        // Test a mobile wetting line requiring water on the far
        // endpoint, as opposed to a completely filled first ring.
        const Real almostFull = m_scheme >= 8 ? .5 : 1 - 1.e-7;
        if (ci < almostFull)
          m_rows[j].interior = false;
        if (cj < almostFull)
          m_rows[i].interior = false;
        const Real rate =
          (ci + cj) > 0 ? ((ci * a.u + cj * b.u) / (ci + cj) - v).dot(e.area) : 0;
        const Real relative = rate - (m_body && e.axis == 2 ? m_body->swept[i] : 0);
        e.coverage = relative >= 0 ? trace(i, j, e.axis) : trace(j, i, e.axis);
        e.flux =
          relative * e.coverage - e.stiffness * (m_rows[i].head - m_rows[j].head);
        if (m_scheme >= 3)
        {
          const bool left = v.x() * e.area.x() < 0;
          e.flux -=
            v.x() * correction(e.face, e.area.x(), left ? a : b, left ? ci : cj, z);
          if (m_scheme == 30 || m_scheme == 32)
          {
            const bool outward = v.z() * e.area.z() < 0;
            e.flux -= v.z() *
              correction(
                e.face, e.area.z(), outward ? a : b, outward ? ci : cj, z, true);
          }
          if (m_scheme >= 27 && m_scheme <= 29 && e.axis == 2 && a.film &&
            ci < almostFull && e.flux > 0)
          {
            e.flux = 0;
            e.coverage = 0;
          }
          (e.flux > 0 ? a : b).out += std::abs(e.flux);
        }
      }
      for (auto& p : m_ports)
      {
        const auto i = p.i;
        auto& a = m_nodes[i];
        const Real rate = (a.u - v).dot(p.area);
        m_rows[i].interior = false;
        m_rows[i].lower = 0;
        p.coverage = rate >= 0 ? a.water / a.volume : a.flat;
        p.flux = rate * p.coverage - m_rows[i].head * p.area.squaredNorm() / a.volume;
        if (m_scheme >= 3)
        {
          const Real c = v.x() * p.area.x() < 0 ? a.water / a.volume : a.flat;
          p.flux -= v.x() * correction(p.face, p.area.x(), a, c, z);
          if (m_scheme == 30 || m_scheme == 32)
          {
            const Real cz = v.z() * p.area.z() < 0 ? a.water / a.volume : a.flat;
            p.flux -= v.z() * correction(p.face, p.area.z(), a, cz, z, true);
          }
          a.out += std::max(0., p.flux);
        }
      }
      for (auto& a : m_nodes)
      {
        const Real swept = a.out * m_dt;
        // Leave the implicit frame flux only on edges with water
        // remaining at both endpoints. Either sign of recoil is possible.
        // A marginally drained support can retain cancellation roundoff
        // in momentum divided by almost zero mass. Reserve 10% for
        // recoil and pressure transport in the new trials.
        const Real capacity = (m_scheme >= 5 ? .9 : 1.) * a.water;
        a.flat = std::clamp(2 * (capacity - swept) / a.volume, 0., 1.);
        a.out = swept > capacity ? capacity / swept : 1;
      }
      for (auto& e : m_edges)
      {
        const Index i = e.i, j = e.j;
        const Real factor = m_nodes[e.flux > 0 ? i : j].out;
        if (m_scheme >= 10)
        {
          const auto& a = m_nodes[i];
          const auto& b = m_nodes[j];
          m_rows[i].lower =
            std::max(m_rows[i].lower, -b.flat * b.volume / (2 * m_dt * m_rows[j].diag));
          m_rows[j].lower =
            std::max(m_rows[j].lower, -a.flat * a.volume / (2 * m_dt * m_rows[i].diag));
        }
        e.flux *= factor;
        e.coverage *= factor;
        if (m_scheme >= 3)
          e.coverage = std::min({e.coverage, m_nodes[i].flat, m_nodes[j].flat});
        m_rows[i].rhs -= e.flux;
        m_rows[j].rhs += e.flux;
        m_frame[i] += e.coverage * e.area;
        m_frame[j] -= e.coverage * e.area;
      }
      for (auto& p : m_ports)
      {
        if (p.flux > 0)
          p.flux *= m_nodes[p.i].out;
        if (m_scheme >= 3)
          p.coverage = std::min(p.coverage, m_nodes[p.i].flat);
        m_rows[p.i].rhs -= p.flux;
        m_frame[p.i] += p.coverage * p.area;
      }
      // Projected SOR solves the lumped tensor pressure inequality.
      // Terminate on the unrelaxed local correction in fill fraction.
      std::vector<Index> candidates;
      for (Index i = 0; i < count; ++i)
      {
        const auto& a = m_nodes[i];
        if (a.water > 0 || m_rows[i].rhs > 0 || m_pressure[i] > 0)
          candidates.push_back(i);
      }
      const Index sweeps = relax(candidates, recoil);
      v -= recoil;
      for (auto& e : m_edges)
      {
        const Index i = e.i, j = e.j;
        auto& a = m_nodes[i];
        auto& b = m_nodes[j];
        const Real jump = m_pressure[i] - m_pressure[j];
        e.flux += e.coverage * recoil.dot(e.area) + e.stiffness * jump;
        const Vec impulse = (jump - (m_rows[i].head - m_rows[j].head)) * e.area;
        const Real ci = a.water / a.volume, cj = b.water / b.volume;
        if (ci + cj > 0)
        {
          a.impulse += (ci / (ci + cj)) * impulse;
          b.impulse += (cj / (ci + cj)) * impulse;
        }
      }
      for (auto& p : m_ports)
      {
        const Index i = p.i;
        auto& a = m_nodes[i];
        p.flux += p.coverage * recoil.dot(p.area) +
          m_pressure[i] * p.area.squaredNorm() / a.volume;
        a.impulse += (m_pressure[i] - m_rows[i].head) * p.area;
      }
      return sweeps;
    }

    /// @returns Sweep count on @p candidates, updating translational @p recoil.
    Index relax(const std::vector<Index>& candidates, Vec& recoil)
    {
      constexpr Real omega = 1.65, tolerance = 1.e-12;
      constexpr Index limit = 3000;
      for (Index iter = 1; iter <= limit; ++iter)
      {
        Real defect = 0;
        for (Index i : candidates)
        {
          const auto& r = m_rows[i];
          const auto& a = m_nodes[i];
          Real b = r.rhs - m_frame[i].dot(recoil);
          for (Index l = 0; l < 6; ++l)
            b += r.k[l] * m_pressure[r.adjacent[l]];
          const Real delta = omega * (b / r.diag - m_pressure[i]);
          const Real change =
            r.interior ? delta : std::max(r.lower - m_pressure[i], delta);
          if (change != 0)
          {
            m_pressure[i] += change;
            recoil.x() += m_inverse * change * a.wall.x();
            recoil.z() += m_inverse * change * a.wall.z();
            defect = std::max(defect, std::abs(change) * r.diag / a.volume);
          }
        }
        if (defect * m_dt < tolerance)
          return iter;
      }
      Alert::Exception() << "Pressure iteration exhausted." << Alert::Raise;
      return limit;
    }

    friend class Flood;
    friend class Power;

    public:
      /**
       * @param input Physical data, step controls and treatment.
       * @param output Time history and balance diagnostics.
       * @param body Optional deforming boundary.
       * @param gap Release clearance in radii.
       */
      void run(std::istream& input, std::ostream& output, Boundary* body = nullptr,
        Real gap = 0, Study* study = nullptr)
      {
        m_body = body;
        Real radius, speed, angle, mass, h, dr, extent, duration;
        Integer skin;
        std::string mode;
        if (!(input >> mode >> radius >> speed >> angle >> mass >> h >> dr >> extent >>
              duration >> m_dt >> m_scheme >> skin) ||
          !(radius > 0 && speed > 0 && mass >= 0 && h > 0 && dr > 0 && extent > 1 &&
            duration > 0 && m_dt > 0))
          Alert::Exception() << "Invalid entry inputs." << Alert::Raise;
        m_still = mode == "still";
        const bool free = mass > 0;
        const Real unit = rho * std::pow(radius, 3);
        m_inverse = free ? 2 * unit / mass : 0;
        m_g = gravity * radius / (speed * speed);
        constexpr Real atmosphereToVapour = 99000; // Pa, E1 opening trial.
        m_cavitation = atmosphereToVapour / (rho * speed * speed);
        constexpr Real nu = 1.e-6; // Water kinematic viscosity in m²/s.
        m_cf = skin ? .075 / std::pow(std::log10(2 * radius * speed / nu) - 2, 2) : 0;
        mesh(h, dr, mode == "early", extent);
        Vec v(std::cos(angle * pi / 180), 0, -std::sin(angle * pi / 180));
        if (m_still)
          v.setZero();
        Real z = 1 + gap, time = 0;
        if (gap != 0)
        {
          for (auto& a : m_nodes)
            a.water = a.volume * std::clamp(.5 + (a.depth - gap) / a.width, 0., 1.);
        }
        const Index count = m_nodes.size();
        const auto initial = sum();
        Budget exportFlow{0, 0, Vec::Zero()};
        Vec total = Vec::Zero();
        Real work = 0, mixing = 0, pressureWork = 0;
        output << "t,z,vx,vz,drag,lift,wet,loaded,frontB,frontL,rearB,rearL,sidesB,"
                  "sidesL,bellyB,bellyL,upperB,upperL,steep,dm,dx,dz,dE,work,projection,"
                  "mixing,energy,umax,over,iter,nodes,full,suction,film,filmLift"
               << std::setprecision(15);
        if (study)
        {
          output
            << ",wallP,fluidP,lossP,wallF,fluidF,lossF,mixStep,graph,norm,bodyNorm,"
               "gap,slack,carrier,frame,geometry,defect,light,loadedAbs,pull,filmNorm,"
               "filmDefect,wallPower,waterPower";
        }
        if (body)
          body->record(true, output);
        output << std::endl;
        Optional<Real> plane;
        Real lastLoad = 0;
        const Real step = m_dt;
        while (time < duration - step * 1.e-8)
        {
          m_dt = std::min(step, duration - time);
          if (study)
            v = study->translation(time, m_dt, v);
          const Vec before = v;
          const auto oldExport = exportFlow;
          const Vec oldTotal = total;
          const Real oldWork = work, oldMixing = mixing, oldPressure = pressureWork;
          std::vector<Node> saved;
          if (body)
          {
            body->begin(m_nodes, m_rows, m_edges, m_ports, m_dt);
            saved = m_nodes;
          }
          while (true)
          {
            if (free)
              v.z() -= m_g * m_dt;
            std::array<Vec, 5> zones;
            for (auto& a : zones)
              a.setZero();
            Real suction = 0, full = 0, wet = 0, loaded = 0, steep = 0;
            Vec reaction = Vec::Zero();
            const auto sweeps = study ? study->project(*this, v, z) : project(v, z);
            const Vec pressureV = v;
            for (Index i : m_skin)
            {
              auto& a = m_nodes[i];
              const Real area = a.wall.norm();
              const Vec normal = a.wall / area;
              const Real c = a.water / a.volume;
              wet += c * area;
              constexpr Real fullTolerance =
                1.e-7; // Same resolution as the phase bound check.
              if (c >= 1 - fullTolerance)
                full += area;
              if (m_pressure[i] != 0)
                loaded += area;
              Vec force = -m_pressure[i] * a.wall;
              if (body)
                body->impulse[i] = force;
              if (m_pressure[i] < 0)
                suction += force.z();
              const Vec relative = a.u - v;
              const Vec tangent = relative - normal.dot(relative) * normal;
              const Vec shear = .5 * m_cf * area * m_dt * (m_pressure[i] > 0 ? c : 0) *
                tangent.norm() * tangent;
              force += shear;
              a.impulse -= shear;
              v.x() += m_inverse * shear.x();
              v.z() += m_inverse * shear.z();
              Index main;
              normal.cwiseAbs().maxCoeff(&main);
              Index zone = main == 0 ? (normal.x() > 0 ? 0 : 1)
                : main == 1          ? 2
                : normal.z() < 0     ? 3
                                     : 4;
              zones[zone] += force;
              reaction += force;
              if (-normal.z() < std::sqrt(.5))
                steep += m_pressure[i] * area;
            }
            if (body && body->split() && !body->update())
            {
              m_nodes = saved;
              v = before;
              exportFlow = oldExport;
              total = oldTotal;
              work = oldWork;
              mixing = oldMixing;
              pressureWork = oldPressure;
              continue;
            }
            reaction.y() = 0;
            total += reaction;
            work -= reaction.dot((v + before) / 2);
            for (Index i = 0; i < count; ++i)
            {
              auto& a = m_nodes[i];
              if (a.mirror)
                a.impulse.y() = 0;
              if (a.water > 0)
              {
                const Vec u = a.u + a.impulse / a.water;
                pressureWork += a.impulse.dot((a.u + u) / 2);
                a.u = u;
              }
              m_momentum[i] = a.u * a.water;
              m_mass[i] = a.water;
            }
            const Real afterPressure = pressureWork;
            for (auto& e : m_edges)
            {
              const Real dm = m_dt * e.flux;
              const Index i = dm > 0 ? e.i : e.j, j = dm > 0 ? e.j : e.i;
              e.antidiffusion.setZero();
              if (m_scheme == 6 || m_scheme == 7 || m_scheme == 9 ||
                (m_scheme >= 11 && m_scheme <= 13) || m_scheme == 18 || m_scheme == 20 ||
                m_scheme == 21 || m_scheme == 22 || m_scheme == 24 || m_scheme == 25 ||
                m_scheme == 27 || m_scheme == 29)
              {
                const auto& row = m_rows[i];
                const Index up = 2 * e.axis + (i > j);
                e.antidiffusion.setZero();
                if (row.k[up] > 0 && m_nodes[i].water > 0 && m_nodes[j].water > 0)
                {
                  const auto& back = m_nodes[row.adjacent[up]];
                  if (back.water > 0)
                  {
                    const Real courant = std::min(1., std::abs(dm) / m_nodes[i].water);
                    for (Index d = 0; d < 3; ++d)
                    {
                      const Real l = m_nodes[i].u[d] - back.u[d];
                      const Real r = m_nodes[j].u[d] - m_nodes[i].u[d];
                      if (l * r > 0)
                        e.antidiffusion[d] = dm * (1 - courant) * l * r / (l + r);
                    }
                  }
                }
              }
              if (m_scheme >= 14 && m_scheme <= 17)
              {
                const auto& a = m_nodes[i];
                const auto& b = m_nodes[j];
                const Real wet = std::min(a.water / a.volume, b.water / b.volume);
                e.antidiffusion.setZero();
                if (wet > 0 && m_scheme <= 15)
                {
                  const Real courant = std::min(1., std::abs(dm) / a.water);
                  e.antidiffusion = dm * .5 * (1 - courant) * wet * (b.u - a.u);
                }
              }
              const Vec dp = dm * m_nodes[i].u + e.antidiffusion;
              m_mass[e.i] -= dm;
              m_mass[e.j] += dm;
              m_momentum[e.i] -= dp;
              m_momentum[e.j] += dp;
            }
            for (const auto& p : m_ports)
            {
              const Real dm = m_dt * p.flux;
              Vec u = Vec::Zero();
              if (dm > 0)
                u = m_nodes[p.i].u;
              exportFlow.add(dm, u);
              m_mass[p.i] -= dm;
              m_momentum[p.i] -= dm * u;
            }
            if ((!study || study->midpoint) &&
              (m_scheme == 16 || m_scheme == 17 || m_scheme == 19 || m_scheme == 23 ||
                m_scheme == 26 || m_scheme == 28 || m_scheme >= 30))
            {
              // Explicit midpoint predictor from donor transport. Use
              // centred transport only between water-bearing supports.
              for (Index i = 0; i < count; ++i)
              {
                auto& a = m_nodes[i];
                if (m_mass[i] > 0)
                  a.impulse = (a.u + m_momentum[i] / m_mass[i]) * .5;
                else
                  a.impulse = a.u;
              }
              for (auto& e : m_edges)
              {
                const Real dm = m_dt * e.flux;
                const auto& a = m_nodes[e.i];
                const auto& b = m_nodes[e.j];
                Real wet = std::min({a.water / a.volume, b.water / b.volume,
                  m_mass[e.i] / a.volume, m_mass[e.j] / b.volume});
                if (wet > 0)
                {
                  if (m_scheme == 31 || m_scheme == 32)
                  {
                    wet /= std::max({a.water / a.volume, b.water / b.volume,
                      m_mass[e.i] / a.volume, m_mass[e.j] / b.volume});
                  }
                  e.antidiffusion =
                    dm * wet * ((a.impulse + b.impulse) * .5 - (dm > 0 ? a.u : b.u));
                  m_momentum[e.i] -= e.antidiffusion;
                  m_momentum[e.j] += e.antidiffusion;
                }
              }
            }
            if (body)
            {
              for (Index i = 0; i < count; ++i)
                m_nodes[i].volume = body->capacity[i];
            }
            // Independent mixing ledger: variance of all donor velocities
            // about the receiving mean, including the retained mass.
            Real umax = 0, over = 0;
            for (Index i = 0; i < count; ++i)
            {
              auto& a = m_nodes[i];
              const Real c = m_mass[i] / a.volume;
              over = std::max(over, c - 1);
              constexpr Real phaseTolerance = 1.e-7;
              if (!(c >= -phaseTolerance && c <= 1 + phaseTolerance))
              {
                Alert::Exception()
                  << "Phase bound " << c << " at " << i << " t=" << time << Alert::Raise;
              }
              a.impulse = a.u;
              a.water = std::max(0., m_mass[i]);
              if (a.water > 0)
                a.u = m_momentum[i] / a.water;
              else
                a.u.setZero();
              if (a.mirror)
                a.u.y() = 0;
              umax = std::max(umax, a.u.norm());
            }
            // Sum retained and incoming kinetic variances without a second
            // mass field. Restore old mass from total minus received flux.
            for (const auto& e : m_edges)
            {
              const Index i = e.flux > 0 ? e.i : e.j, j = e.flux > 0 ? e.j : e.i;
              const Real dm = std::abs(m_dt * e.flux);
              if (m_scheme >= 22 && dm > 0 && m_nodes[i].film && e.axis != 2)
                m_nodes[j].spread = true;
              m_mass[j] -= dm;
              mixing += dm * (m_nodes[i].impulse - m_nodes[j].u).squaredNorm() / 2;
              mixing -= e.antidiffusion.dot(m_nodes[e.j].u - m_nodes[e.i].u);
            }
            for (const auto& p : m_ports)
            {
              if (p.flux < 0)
              {
                m_mass[p.i] += m_dt * p.flux;
                mixing -= m_dt * p.flux * m_nodes[p.i].u.squaredNorm() / 2;
              }
            }
            for (Index i = 0; i < count; ++i)
              mixing += m_mass[i] * (m_nodes[i].impulse - m_nodes[i].u).squaredNorm() / 2;
            Real filmArea = 0, filmLift = 0;
            if (m_scheme >= 18 && (!study || study->film))
            {
              const Vec initialV = v;
              Vec guess = v;
              constexpr Real tolerance = 1.e-13; // Relative to launch speed.
              constexpr Index iterations = 30; // Body mass dominates the wall layer.
              constexpr Real phaseTolerance = 1.e-7;
              for (Index i : m_skin)
              {
                auto& a = m_nodes[i];
                const Real c = a.water / a.volume;
                const bool attach =
                  a.spread || ((m_scheme == 25 || m_scheme == 26) && a.level + z < 0);
                a.film = c >= 1 - phaseTolerance ||
                  (m_scheme != 21 && (a.film || attach) && c > phaseTolerance);
                if (m_scheme == 35 && a.wall.z() > 0)
                  a.film = false;
                if (study && study->supported && m_pressure[i] <= 0)
                  a.film = false;
                a.spread = false;
              }
              if (body && body->split())
              {
                body->film(
                  m_nodes, m_pressure, m_dt * (study ? study->tension : m_cavitation), v);
                for (Index i : m_skin)
                  m_nodes[m_rows[i].adjacent[5]].impulse.setZero();
              }
              else
              {
                for (Index iteration = 0; iteration < iterations; ++iteration)
                {
                  Vec next = initialV;
                  for (Index i : m_skin)
                  {
                    auto& a = m_nodes[i];
                    a.impulse.setZero();
                    if (!a.film)
                      continue;
                    Vec n = a.wall.normalized();
                    if (a.mirror)
                      n.y() = 0;
                    auto& b = m_nodes[m_rows[i].adjacent[5]];
                    b.impulse.setZero();
                    Vec relative = guess - a.u;
                    if (body)
                      relative += body->speed[i];
                    const Real impulse = a.water * relative.dot(n) / n.squaredNorm();
                    // In the extended sheet model a mixed support just
                    // outside the wall can move with the attached layer.
                    const Real fill = b.water / b.volume;
                    const bool sheet = m_scheme == 34 ||
                      (m_scheme == 33 && a.water >= (1 - phaseTolerance) * a.volume);
                    Real outer = 0;
                    if (sheet && fill > phaseTolerance && fill < 1 - phaseTolerance)
                      outer = b.water * (guess - b.u).dot(n) / n.squaredNorm();
                    const Real tension =
                      m_scheme == 29 ? 0 : m_dt * (study ? study->tension : m_cavitation);
                    if (impulse + outer < -(tension + m_pressure[i]) * a.wall.norm())
                    {
                      a.film = false;
                      continue;
                    }
                    a.impulse = impulse * n;
                    b.impulse = outer * n;
                    next -= m_inverse * (a.impulse + b.impulse);
                  }
                  next.y() = 0;
                  if ((next - guess).norm() < tolerance)
                  {
                    v = next;
                    break;
                  }
                  guess = next;
                  if (iteration + 1 == iterations)
                    Alert::Exception() << "Film recoil failed." << Alert::Raise;
                }
              }
              total -= reaction;
              work += reaction.dot((initialV + before) / 2);
              for (Index i : m_skin)
              {
                auto& a = m_nodes[i];
                if (!a.film)
                  continue;
                filmArea += a.wall.norm();
                const Vec u = a.u + a.impulse / a.water;
                pressureWork += a.impulse.dot((a.u + u) / 2);
                a.u = u;
                auto& b = m_nodes[m_rows[i].adjacent[5]];
                if (b.impulse.squaredNorm() > 0)
                {
                  const Vec next = b.u + b.impulse / b.water;
                  pressureWork += b.impulse.dot((b.u + next) / 2);
                  b.u = next;
                  a.impulse += b.impulse;
                }
                if (body)
                  body->impulse[i] -= a.impulse;
                reaction -= a.impulse;
                filmLift -= a.impulse.z();
                const Vec normal = a.wall.normalized();
                Index main;
                normal.cwiseAbs().maxCoeff(&main);
                const Index zone = main == 0 ? (normal.x() > 0 ? 0 : 1)
                  : main == 1                ? 2
                  : normal.z() < 0           ? 3
                                             : 4;
                zones[zone] -= a.impulse;
                if (a.impulse.dot(normal) < 0)
                  suction -= a.impulse.z();
                if (-normal.z() < std::sqrt(.5))
                  steep += a.impulse.dot(normal);
              }
              reaction.y() = 0;
              work -= reaction.dot((v + before) / 2);
              total += reaction;
            }
            if (body && std::getenv("S1_TRACE"))
            {
              std::cerr << "pressure_area " << loaded << " film_area " << filmArea
                        << " filmZ " << filmLift << " Iz " << reaction.z() << std::endl;
            }
            if (body && !body->split() && !body->update())
            {
              m_nodes = saved;
              v = before;
              exportFlow = oldExport;
              total = oldTotal;
              work = oldWork;
              mixing = oldMixing;
              pressureWork = oldPressure;
              continue;
            }
            time += m_dt;
            z += m_dt * v.z();
            const auto now = sum();
            const Vec residual =
              now.momentum - initial.momentum + exportFlow.momentum + total;
            output << time << ',' << z << ',' << v.x() << ',' << v.z() << ','
                   << -2 * reaction.x() << ',' << 2 * reaction.z() << ',' << 2 * wet
                   << ',' << 2 * loaded;
            for (const auto& a : zones)
              output << ',' << -2 * a.x() << ',' << 2 * a.z();
            output << ',' << 2 * steep << ','
                   << 2 * (now.water - initial.water + exportFlow.water) << ','
                   << 2 * residual.x() << ',' << 2 * residual.z() << ','
                   << 2 *
                (now.energy - initial.energy + exportFlow.energy - pressureWork + mixing)
                   << ',' << 2 * work << ',' << 2 * (work - pressureWork) << ','
                   << 2 * mixing << ',' << 2 * now.energy << ',' << umax << ',' << over
                   << ',' << sweeps << ',' << count << ',' << 2 * full << ','
                   << 2 * suction << ',' << 2 * filmArea << ',' << 2 * filmLift;
            if (study)
            {
              const Real load = study->record(output, *this, pressureV, v,
                pressureWork - afterPressure, mixing - oldMixing);
              constexpr Real threshold = 1.e-10; // S2 release test in units of rho R^3 U.
              if (load > threshold)
                lastLoad = time;
            }
            if (body)
              body->record(false, output);
            output << std::endl;
            if (!std::isfinite(umax + now.energy))
              Alert::Exception() << "Nonfinite state." << Alert::Raise;
            break;
          }
          if (mode == "soft" && z <= -.25)
            Alert::Exception() << "Centre below chart limit." << Alert::Raise;
          if (mode == "tail")
          {
            // S3 steel observation window in R/U after the first rising return.
            constexpr Real quiet = 2, limit = 12;
            if (!plane && z >= 1 && v.z() > 0)
              plane = time;
            if (z <= -.25 ||
              (plane && (time - *plane >= limit || (z >= 1 && time - lastLoad >= quiet))))
              break;
          }
          if (mode == "shot" && (z >= 1 || z <= -.25))
            break;
        }
      }
  };
}

#endif
