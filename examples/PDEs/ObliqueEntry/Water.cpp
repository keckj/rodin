/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#include "L1/Line.h"
#include <Rodin/Alert/Exception.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <numbers>

namespace
{
  using namespace Rodin;
  using Field = std::vector<Real>;
  using Entry::Line;

  struct Point
  {
    Real t, x, z;
  };

  /// Piecewise linear centre motion above the reference pole.
  class Motion
  {
    std::vector<Point> m_data;

    public:
      explicit Motion(const std::string& path)
      {
        std::ifstream input(path);
        Point p;
        while (input >> p.t >> p.x >> p.z)
          m_data.push_back(p);
        if (m_data.size() < 2)
          Alert::Exception() << "Missing motion." << Alert::Raise;
      }

      Point operator()(Real t) const
      {
        auto b = std::lower_bound(
          m_data.begin() + 1, m_data.end(), t, [](auto p, Real u) { return p.t < u; });
        if (b == m_data.end())
          Alert::Exception() << "Past saved motion." << Alert::Raise;
        auto a = b - 1;
        Real f = (t - a->t) / (b->t - a->t);
        return {t, std::lerp(a->x, b->x, f), std::lerp(a->z, b->z, f)};
      }
  };

  Field grid(Real h, Real patch, Real end, bool symmetric = false)
  {
    Field half{0};
    // Keep the last strip wider than half a regular interval.
    constexpr Real growth = 1.28;
    while (half.back() + 1.5 * h < end)
    {
      half.push_back(half.back() + h);
      if (half.back() >= patch)
        h *= growth;
    }
    half.push_back(end);
    if (!symmetric)
      return half;
    Field x;
    for (auto i = half.rbegin(); i + 1 != half.rend(); ++i)
      x.push_back(-*i);
    x.insert(x.end(), half.begin(), half.end());
    return x;
  }

  Real square(Real x)
  {
    return x * x;
  }

  struct Pair
  {
    Real b, l;
  };

  /**
   * @brief Three-dimensional graph over a fixed horizontal mesh between window shifts.
   *
   * ## Architecture
   *
   * The three Rodin P1 factors give the mass and stiffness of each line.
   * Contract the mapped energy on coordinate rectangles. The upper trace
   * is bounded by the atmospheric Bernoulli update. Its multiplier measures
   * clearance. The interior rows have no source. Rebuild all metrics each step.
   */
  class Water
  {
    Line m_x, m_y, m_s;
    int m_n, m_m, m_k, m_plane, m_size;
    Real m_g, m_origin = 0, m_bottom;
    int m_order;
    Real m_filter;
    Real m_initialMass = 0;
    Field m_area, m_eta, m_phi, m_free, m_flux, m_rhs, m_diag, m_slope, m_depth;
    std::array<Field, 7> m_coeff;
    std::array<int, 7> m_offset;
    Field m_r, m_p, m_ap, m_inv;
    std::vector<int> m_active;
    Real m_residual;
    Real m_inelastic = 0, m_change = 0, m_geometry = 0, m_sweep = 0;
    Field m_previous, m_oldFlux;
    int m_iterations;
    Pair m_impulse{}, m_wall{}, m_removed{};
    Real m_work = 0, m_absWork = 0, m_massOut = 0, m_energyOut = 0;
    std::array<Pair, 3> m_zones{};
    std::ofstream m_profiles;

    Real derivative(const Field& f, int i, int axis) const
    {
      const auto& line = axis == 0 ? m_x : axis == 1 ? m_y : m_s;
      int a = axis == 0 ? 1 : axis == 1 ? m_n : m_plane;
      int j = (i / a) % line.x.size();
      return (f[i + (j + 1 < int(line.x.size()) ? a : 0)] - f[i - (j ? a : 0)]) /
        (2 * line.mass[j]);
    }

    // A spring of strength c adds c (v_i-v_j)^2 to the Dirichlet integral.
    void add(int i, int slot, Real c)
    {
      m_coeff[slot][i] -= c;
      m_diag[i] += c;
      m_diag[i + m_offset[slot]] += c;
    }

    void assemble()
    {
      std::fill(m_diag.begin(), m_diag.end(), 0);
      for (auto& c : m_coeff)
        std::fill(c.begin(), c.end(), 0);
      for (int j = 0; j < m_plane; ++j)
        m_depth[j] = 1 + m_eta[j] / m_bottom;
      for (int k = 0; k < m_k - 1; ++k)
      {
        Real ds = m_s.x[k + 1] - m_s.x[k];
        Real w = 1 - (m_s.x[k] + ds / 2) / m_bottom;
        for (int j = 0; j < m_plane; ++j)
        {
          int i = k * m_plane + j;
          add(i, 2, m_area[j] * m_s.stiffness[k] / m_depth[j]);
          for (int d = 0; d < 2; ++d)
          {
            int a = d == 0 ? 1 : m_n;
            int l = d == 0 ? j % m_n : j / m_n;
            const auto& line = d == 0 ? m_x : m_y;
            if (l + 1 == int(line.x.size()))
              continue;
            Real width = d == 0 ? m_y.mass[j / m_n] : m_x.mass[j % m_n];
            Real dx = line.x[l + 1] - line.x[l];
            Real slope = w * (m_eta[j + a] - m_eta[j]) / dx;
            Real depth = (m_depth[j] + m_depth[j + a]) / 2;
            Real horizontal = width * depth * ds * line.stiffness[l] / 2;
            Real vertical = width * square(slope) * dx * m_s.stiffness[k] / (2 * depth);
            add(i, d, horizontal);
            add(i + m_plane, d, horizontal);
            add(i, 2, vertical);
            add(i + a, 2, vertical);
            add(i, 3 + 2 * d, width * slope / 2);
            add(i + a, 4 + 2 * d, -width * slope / 2);
          }
        }
      }
    }

    void apply(const Field& x, Field& y)
    {
      for (int i = 0; i < m_size; ++i)
        y[i] = m_diag[i] * x[i];
      for (int d = 0; d < 7; ++d)
      {
        const auto& c = m_coeff[d];
        int a = m_offset[d];
        for (int i = 0; i < m_size - a; ++i)
          y[i] += c[i] * x[i + a];
        for (int i = 0; i < m_size - a; ++i)
          y[i + a] += c[i] * x[i];
      }
    }

    // Solve the current mixed problem by diagonally scaled conjugate gradients.
    void harmonic()
    {
      for (int j = 0; j < m_plane; ++j)
      {
        if (!m_active[j])
          m_phi[j] = m_free[j];
      }
      apply(m_phi, m_flux);
      Real rho = 0, norm = 0;
      for (int i = 0; i < m_size; ++i)
      {
        bool fixed = i < m_plane && !m_active[i];
        m_inv[i] = fixed ? 0 : 1 / m_diag[i];
        m_r[i] = fixed ? 0 : (i < m_plane ? m_rhs[i] : 0) - m_flux[i];
        m_p[i] = m_inv[i] * m_r[i];
        rho += m_p[i] * m_r[i];
        norm += square(m_r[i]);
      }
      constexpr Real tolerance = 1e-9;
      constexpr int limit = 2800;
      for (int it = 0; norm > square(tolerance); ++it)
      {
        if (it == limit)
          Alert::Exception() << "Harmonic iteration limit." << Alert::Raise;
        ++m_iterations;
        apply(m_p, m_ap);
        Real alpha = rho / std::inner_product(m_p.begin(), m_p.end(), m_ap.begin(), 0.);
        Real tmp = 0;
        norm = 0;
        for (int i = 0; i < m_size; ++i)
        {
          m_phi[i] += alpha * m_p[i];
          m_r[i] -= alpha * m_ap[i];
          tmp += m_inv[i] * square(m_r[i]);
          norm += m_inv[i] > 0 ? square(m_r[i]) : 0;
        }
        for (int i = 0; i < m_size; ++i)
          m_p[i] = m_inv[i] * m_r[i] + (tmp / rho) * m_p[i];
        rho = tmp;
      }
      apply(m_phi, m_flux);
    }

    void contact(Point body, Real dt)
    {
      m_iterations = 0;
      for (int j = 0; j < m_plane; ++j)
      {
        Real x = m_x.x[j % m_n] + m_origin - body.x, y = m_y.x[j / m_n];
        Real r2 = x * x + y * y;
        m_slope[j] = r2 < 1 ? std::sqrt(1 - r2) : 0;
        Real gap = 1 + body.z - m_slope[j] - m_eta[j];
        m_rhs[j] = m_area[j] * gap / dt;
        if (r2 >= 1)
          m_active[j] = 0;
        else if (gap <= 0)
          m_active[j] = 1;
      }
      // Alternate contact flux and atmospheric trace until both inequalities hold.
      constexpr int limit = 40;
      for (int pass = 0; pass < limit; ++pass)
      {
        harmonic();
        int changes = 0;
        m_residual = 0;
        for (int j = 0; j < m_plane; ++j)
        {
          if (m_active[j] && m_phi[j] > m_free[j])
          {
            m_active[j] = 0;
            ++changes;
          }
          else if (!m_active[j] && m_slope[j] > 0 && m_flux[j] > m_rhs[j])
          {
            m_active[j] = 1;
            ++changes;
          }
          else if (m_active[j])
            m_residual += square(m_flux[j] - m_rhs[j]);
        }
        if (!changes)
        {
          for (int i = m_plane; i < m_size; ++i)
            m_residual += square(m_flux[i]);
          m_residual = std::sqrt(m_residual);
          return;
        }
      }
      Alert::Exception() << "Contact iteration limit." << Alert::Raise;
    }

    // The unsteady part of tank pressure cancels the side and bottom
    // contributions to the momentum integral. Integrate the remaining head.
    Real kinetic(int i) const
    {
      int j = i % m_plane;
      Real w = -derivative(m_phi, i, 2) / m_depth[j];
      Real f = 1 - m_s.x[i / m_plane] / m_bottom;
      return (square(w) +
               square(derivative(m_phi, i, 0) - f * w * derivative(m_eta, j, 0)) +
               square(derivative(m_phi, i, 1) - f * w * derivative(m_eta, j, 1))) /
        2;
    }

    void tank(Real dt)
    {
      for (int j = 0; j < m_plane; ++j)
      {
        m_wall.l -=
          2 * dt * m_area[j] * (kinetic(j + m_size - m_plane) + m_g * m_eta[j]);
        if (j % m_n == 0 || j % m_n == m_n - 1)
        {
          Real sum = m_g * square(m_eta[j]) / 2;
          for (int k = 0; k < m_k; ++k)
            sum += m_depth[j] * m_s.mass[k] * kinetic(j + k * m_plane);
          m_wall.b += (j % m_n == 0 ? -1 : 1) * 2 * dt * m_y.mass[j / m_n] * sum;
        }
      }
    }

    // Apply the square of a mass-lumped line Laplacian in each direction.
    // The operator preserves the lumped mean, including on graded strips.
    void smooth(Field& trace, Real dt)
    {
      Real h = m_x.x[m_n / 2 + 1];
      for (int a : {1, m_n})
      {
        const auto& line = a == 1 ? m_x : m_y;
        auto laplace = [&](const Field& f, Field& diff) {
          for (int i = 0; i < m_plane; ++i)
          {
            int k = (i / a) % line.x.size();
            Real value = k ? (f[i - a] - f[i]) * line.stiffness[k - 1] : 0;
            if (k + 1 < int(line.x.size()))
              value += (f[i + a] - f[i]) * line.stiffness[k];
            diff[i] = h * h * value / line.mass[k];
          }
        };
        laplace(trace, m_ap);
        laplace(m_ap, m_p);
        // A uniform alternating mode has eigenvalue 16 after squaring.
        for (int i = 0; i < m_plane; ++i)
          trace[i] -= m_filter * (dt / h) * m_p[i] / 16;
      }
    }

    // Translate both surface traces by the prescribed horizontal increment.
    void remesh(Real delta)
    {
      if (m_order == 0 || delta == 0)
        return;
      if (delta < 0 || delta > m_x.x[m_n / 2 + 1])
        Alert::Exception() << "Shift outside the advancing stencil." << Alert::Raise;
      m_origin += delta;
      for (int j = 0; j < m_plane; j += m_n)
      {
        for (int l = 0; l < m_n - 1; ++l)
        {
          const auto& x = m_x.x;
          Real f = delta / (x[l + 1] - x[l]);
          int i = j + l;
          Real eta = std::lerp(m_eta[i], m_eta[i + 1], f);
          Real psi = std::lerp(m_free[i], m_free[i + 1], f);
          if (m_order == 3 && l && l + 2 < m_n)
          {
            eta = psi = 0;
            for (int u = -1; u <= 2; ++u)
            {
              Real value = 1;
              for (int v = -1; v <= 2; ++v)
              {
                if (v != u)
                  value *= (x[l] + delta - x[l + v]) / (x[l + u] - x[l + v]);
              }
              eta += m_eta[i + u] * value;
              psi += m_free[i + u] * value;
            }
          }
          m_rhs[i] = eta;
          m_flux[i] = psi;
        }
        int last = j + m_n - 1;
        m_rhs[last] = m_eta[last];
        m_flux[last] = m_free[last];
        for (int i : {j, last})
        {
          Real da = (i == j ? 1 : -1) * 2 * m_y.mass[j / m_n];
          m_massOut += da * delta * m_eta[i];
          m_removed.l += da * delta * m_phi[i];
          m_removed.b -= da * m_phi[i] * (m_rhs[i] - m_eta[i]);
          Real energy = m_g * square(m_eta[i]) / 2;
          for (int k = 0; k < m_k; ++k)
            energy += kinetic(i + k * m_plane) * m_s.mass[k] * m_depth[i];
          m_energyOut += da * delta * energy;
        }
      }
      m_eta.swap(m_rhs);
      std::copy_n(m_flux.begin(), m_plane, m_free.begin());
    }

    public:
      Water(Real h, Real patch, Real width, Real g, int order, Real filter,
        bool test = false, Real column = 0)
        : m_x(grid(h, patch, width, true)),
          m_y(grid(h, patch, width)),
          m_s(grid(h, column, width)),
          m_n(m_x.x.size()),
          m_m(m_y.x.size()),
          m_k(m_s.x.size()),
          m_plane(m_n * m_m),
          m_size(m_plane * m_k),
          m_g(g),
          m_bottom(width),
          m_order(order),
          m_filter(filter),
          m_area(m_plane),
          m_eta(m_plane),
          m_phi(m_size),
          m_free(m_plane),
          m_flux(m_size),
          m_rhs(m_plane),
          m_diag(m_size),
          m_slope(m_plane),
          m_depth(m_plane),
          m_offset{
            1, m_n, m_plane, m_plane + 1, m_plane - 1, m_plane + m_n, m_plane - m_n},
          m_r(m_size),
          m_p(m_size),
          m_ap(m_size),
          m_inv(m_size),
          m_active(m_plane)
      {
        for (auto& c : m_coeff)
          c.resize(m_size);
        for (int j = 0; j < m_plane; ++j)
          m_area[j] = m_x.mass[j % m_n] * m_y.mass[j / m_n];
        if (test)
          return;
        std::cout
          << std::setprecision(13)
          << "t,x,d,B,L,area,rim,wake,frontB,frontL,rearB,rearL,bellyB,bellyL,mass,Px,Pz,"
             "E,work,absWork,dm,dx,dz,de,slope,residual,cg,dofs,peak,fx,fz,wallX,wallZ,"
             "kick,geometry,trace,pressure,exportE,exportZ,exportX,exportM,frontA,rearA,"
             "bellyA"
          << std::endl;
        m_profiles.open("surface.csv");
        m_profiles << "t,x,y,z,p\n" << std::setprecision(10);
      }

      // Harmonic mode on a wavy top in a box of half-width and depth one.
      void check(Real h)
      {
        const Real pi = std::numbers::pi, k = std::sqrt(2.) * pi;
        constexpr Real height = .1;
        Real f2 = 0, e2 = 0, q2 = 0, dq2 = 0;
        Field exact(m_size), flux(m_plane);
        for (int j = 0; j < m_plane; ++j)
        {
          Real x = m_x.x[j % m_n], y = m_y.x[j / m_n];
          Real u = std::cos(pi * x) * std::cos(pi * y);
          Real gx = -pi * std::sin(pi * x) * std::cos(pi * y);
          Real gy = -pi * std::cos(pi * x) * std::sin(pi * y);
          m_eta[j] = height * u;
          Real r = k * (1 + m_eta[j]);
          m_free[j] = u * std::cosh(r) / std::cosh(k);
          flux[j] = (u * k * std::sinh(r) - height * (gx * gx + gy * gy) * std::cosh(r)) /
            std::cosh(k);
          for (int l = 0; l < m_k; ++l)
            exact[j + l * m_plane] = u * std::cosh(r * (1 - m_s.x[l])) / std::cosh(k);
        }
        m_iterations = 0;
        assemble();
        harmonic();
        for (int j = 0; j < m_plane; ++j)
        {
          q2 += m_area[j] * square(flux[j]);
          dq2 += m_area[j] * square(m_flux[j] / m_area[j] - flux[j]);
          for (int l = 0; l < m_k; ++l)
          {
            Real volume = m_area[j] * m_s.mass[l] * m_depth[j];
            int i = j + l * m_plane;
            e2 += volume * square(m_phi[i] - exact[i]);
            f2 += volume * square(exact[i]);
          }
        }
        Field ones(m_size, 1);
        apply(ones, m_ap);
        std::cout << std::setprecision(12) << h << ',' << m_k << ','
                  << (m_s.x.back() - m_s.x[m_k - 2]) << ',' << m_size << ','
                  << std::sqrt(e2 / f2) << ',' << std::sqrt(dq2 / q2) << ','
                  << std::sqrt(
                       std::inner_product(m_ap.begin(), m_ap.end(), m_ap.begin(), 0.))
                  << ',' << m_iterations << std::endl;
      }

      bool step(Point old, Point body, bool save)
      {
        Real dt = body.t - old.t;
        m_previous = m_phi;
        m_oldFlux = m_flux;
        if (old.t == 0)
        {
          for (int j = 0; j < m_plane; ++j)
          {
            Real r2 = square(m_x.x[j % m_n]) + square(m_y.x[j / m_n]);
            m_eta[j] = std::min(0., 1 + old.z - std::sqrt(std::max(0., 1 - r2)));
            m_initialMass += 2 * m_area[j] * m_eta[j];
            m_depth[j] = 1 + m_eta[j] / m_bottom;
          }
        }
        remesh(body.x - old.x);
        if (m_filter > 0)
        {
          smooth(m_free, dt);
          smooth(m_eta, dt);
        }
        assemble();
        contact(body, dt);
        tank(dt);
        apply(m_previous, m_ap);
        // Difference the two field energies by polarization at fixed new geometry.
        for (int i = 0; i < m_size; ++i)
        {
          m_inelastic += (m_phi[i] - m_previous[i]) * (m_flux[i] - m_ap[i]);
          m_geometry += m_previous[i] * (m_ap[i] - m_oldFlux[i]);
        }
        Real px = 0, pz = 0, mass = 0, energy = 0, area = 0, rim = 0, wake = 0, slope = 0,
             peak = 0;
        Pair impulse{};
        std::array<Real, 3> sectorArea{};
        for (int j = 0; j < m_plane; ++j)
        {
          Real x = m_x.x[j % m_n] + m_origin - body.x, y = m_y.x[j / m_n];
          Real w = 2 * m_area[j];
          Real ex = derivative(m_eta, j, 0), ey = derivative(m_eta, j, 1);
          Real ax = derivative(m_phi, j, 0), ay = derivative(m_phi, j, 1);
          Real q = m_flux[j] / m_area[j];
          Real uz = (q + ex * ax + ey * ay) / (1 + ex * ex + ey * ey);
          Real bernoulli =
            (uz * (q + ex * ax + ey * ay) - ax * ax - ay * ay) / 2 - m_g * m_eta[j];
          Real dp = m_free[j] - m_phi[j];
          m_change += w * (m_free[j] - m_previous[j]) * q;
          m_sweep -= w * dp * q;
          m_free[j] = m_phi[j] + dt * bernoulli;
          Real h = m_eta[j] + dt * q;
          m_rhs[j] = h;
          if (j % m_n == 0 || j % m_n == m_n - 1)
          {
            m_removed.b +=
              (j % m_n == 0 ? -1 : 1) * 2 * m_y.mass[j / m_n] * m_phi[j] * (h - m_eta[j]);
          }
          if (m_active[j])
          {
            Real nz = m_slope[j];
            if (nz < std::sqrt(std::numeric_limits<Real>::epsilon()) * 16)
            {
              std::cerr << "Equator at " << body.t << std::endl;
              return false;
            }
            int zone = std::abs(x) >= std::max(y, nz) ? (x > 0 ? 0 : 1) : 2;
            Real lift = w * dp, brake = lift * x / nz;
            impulse.b += brake;
            impulse.l += lift;
            m_zones[zone].b += brake;
            m_zones[zone].l += lift;
            area += w / nz;
            sectorArea[zone] += w / nz;
            peak = std::max(peak, dp / dt);
          }
          if (save && std::abs(x) < 2 && y < 1.6)
          {
            m_profiles << body.t << ',' << x << ',' << y << ',' << h << ',' << dp / dt
                       << '\n';
          }
          if (x >= 0)
            rim = std::max(rim, h);
          if (x < 0 && !m_active[j])
            wake = std::min(wake, h);
          mass += w * h;
          px -= w * m_phi[j] * ex;
          pz += w * m_phi[j];
          energy += w * (m_phi[j] * q + m_g * square(m_eta[j])) / 2;
          slope = std::max(slope, std::hypot(ex, ey));
        }
        m_eta.swap(m_rhs);
        m_impulse.b += impulse.b;
        m_impulse.l += impulse.l;
        Real work = (impulse.b * (body.x - old.x) - impulse.l * (body.z - old.z)) / dt;
        m_work += work;
        m_absWork += std::abs(work);
        Real dm = mass - m_initialMass + m_massOut,
             dx = px - m_impulse.b - m_wall.b + m_removed.b;
        Real dz = pz + m_impulse.l - m_wall.l + m_removed.l,
             de = energy - m_work + m_energyOut;
        std::cout << body.t << ',' << body.x << ',' << -body.z << ',' << m_impulse.b
                  << ',' << m_impulse.l << ',' << area << ',' << rim << ',' << wake;
        for (auto j : m_zones)
          std::cout << ',' << j.b << ',' << j.l;
        std::cout << ',' << mass << ',' << px << ',' << pz << ',' << energy << ','
                  << m_work << ',' << m_absWork << ',' << dm << ',' << dx << ',' << dz
                  << ',' << de << ',' << slope << ',' << m_residual << ',' << m_iterations
                  << ',' << m_size << ',' << peak << ',' << impulse.b / dt << ','
                  << impulse.l / dt << ',' << m_wall.b << ',' << m_wall.l << ','
                  << m_inelastic << ',' << m_geometry << ',' << m_change << ',' << m_sweep
                  << ',' << m_energyOut << ',' << m_removed.l << ',' << m_removed.b << ','
                  << m_massOut;
        for (auto part : sectorArea)
          std::cout << ',' << part;
        std::cout << std::endl;
        constexpr Real steep = 6;
        return std::isfinite(dm + dx + dz + de) && slope < steep && m_residual <= 1e-7;
      }
  };
}

int main(int argc, char** argv)
{
  if (argc == 2 && std::string(argv[1]) == "check")
  {
    std::cout
      << "h,layersPlusOne,bottomPitch,dofs,phiError,fluxError,constantResidual,iterations"
      << std::endl;
    for (Real column : {0., 1.})
    {
      for (Real h : {.125, .0625, .03125, .025})
        Water(h, 1, 1, 0, 0, 0, true, column).check(h);
    }
    return 0;
  }
  if (argc != 10 && argc != 11)
    return 2;
  Motion path(argv[1]);
  Real dt = std::stod(argv[2]), end = std::stod(argv[3]);
  Water water(std::stod(argv[4]), std::stod(argv[5]), std::stod(argv[6]),
    std::stod(argv[7]), std::stoi(argv[9]), argc == 11 ? std::stod(argv[10]) : 0);
  int every = std::stoi(argv[8]);
  for (int j = 1; (j - 1) * dt < end - 1e-10; ++j)
  {
    Point next = path(std::min(j * dt, end));
    if (!water.step(path((j - 1) * dt), next, j % every == 0 || next.t >= end))
      return 3;
  }
}
