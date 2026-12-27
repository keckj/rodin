// Distributed under the Boost Software License, Version 1.0.
// Standalone inviscid entry test in the translating frame. Unit radius,
// vertical speed and liquid density. No dependence on either production solver.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace
{
  using Scalar = std::vector<double>;
  using Field = std::array<Scalar, 3>;
  using Vec = std::array<double, 3>;
  constexpr double radius = .0262;
  const double angle = 31.9 * std::acos(-1.) / 180;
  const double speed = 21.32 * std::sin(angle);
  const double unit = 1000 * radius * radius * radius * speed;

  // Fraction outside the unit sphere. Integrate the circular section over
  // a square by subtracting signed areas measured from the coordinate axes.
  double aperture(Vec x, int d, double h)
  {
    const double r2 = 1 - x[d] * x[d];
    const double a = std::abs(x[(d + 1) % 3]), b = std::abs(x[(d + 2) % 3]);
    const double l = a - h / 2, u = a + h / 2, v = b - h / 2, w = b + h / 2;
    if (r2 <= std::max(l, 0.) * l + std::max(v, 0.) * v)
      return 1;
    if (u * u + w * w <= r2)
      return 0;
    const double r = std::sqrt(r2);
    auto primitive = [&](double s) {
      return .5 *
        (s * std::sqrt(std::max(0., r2 - s * s)) + r2 * std::asin(std::min(1., s / r)));
    };
    auto quadrant = [&](double s, double t) {
      const double m = std::min(r, std::abs(s));
      const double k = std::min(m, std::sqrt(std::max(0., r2 - t * t)));
      return std::copysign(k * std::abs(t) + primitive(m) - primitive(k), s * t);
    };
    const double f =
      1 - (quadrant(u, w) - quadrant(l, w) - quadrant(u, v) + quadrant(l, v)) / (h * h);
    return f < 1.e-10 ? 0 : (f > 1 - 1.e-10 ? 1 : f);
  }

  struct Tank
  {
    int n, side, top, sx, sy, sz, count;
    std::array<int, 3> stride;
    double h, dt, q, tol, shift;
    // The acceleration of a falling frame cancels gravity in the interior.
    // Impose the hydrostatic head at open boundaries and apply the change
    // of reference velocity due to the pressure impulse after projection.
    double g = 0, depth = 0, down = 1;
    Scalar phi, nextPhi, distance, pressure, rhs, scale;
    Field area, u, next, jump;
    std::vector<int> liquid, cut;
    std::vector<unsigned char> water, solid, valid;
    // Signed normal-pressure load on full polar annuli, grouped by the
    // cut-cell centre relative to the downward pole.
    static constexpr int sectors = 36;
    std::array<double, sectors> verticalImpulse{}, projectedArea{};
    double ix = 0, iz = 0, worst = 0, fastest = 0, pressureError = 0;
    double balance = 0, growth = 0, work = 0, rear = 1, front = -1;
    int iterations = 0;

    template <class F>
    void cells(F f) const
    {
      for (int k = 1; k < sz - 1; ++k)
      {
        for (int j = 1; j < sy - 1; ++j)
        {
          for (int i = 1, p = 1 + sx * (j + sy * k); i < sx - 1; ++i, ++p)
            f(i, j, k, p);
        }
      }
    }

    Vec centre(int i, int j, int k) const
    {
      return {(i - .5 - side) * h, (j - .5) * h, (k - .5 - side + shift) * h};
    }

    Tank(int resolution, int substeps, double width, bool vertical, double tolerance,
      double phase, bool deep)
      : n(resolution),
        side(std::lround(width * n)),
        top(deep ? 2 * n : n / 2),
        sx(2 * side + 2),
        sy(side + 2),
        sz(side + top + 2),
        count(sx * sy * sz),
        stride{1, sx, sx * sy},
        h(1. / n),
        dt(.0001 * speed / (radius * substeps)),
        q(vertical ? 0 : 1 / std::tan(angle)),
        tol(tolerance),
        shift(phase),
        phi(count),
        nextPhi(count),
        distance(count),
        pressure(count),
        rhs(count),
        scale(count),
        water(count),
        solid(count),
        valid(count)
    {
      for (int d = 0; d < 3; ++d)
      {
        area[d].resize(count);
        jump[d].resize(count);
        u[d].resize(count, d == 0 ? -q : (d == 2 ? 1 : 0));
        next[d] = u[d];
      }
      for (int p = 0; p < count; ++p)
      {
        const int i = p % sx, j = (p / sx) % sy, k = p / (sx * sy);
        Vec x = centre(i, j, k);
        phi[p] = x[2] + 1;
        distance[p] = std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) - 1;
        for (int d = 0; d < 3; ++d)
        {
          Vec face = x;
          face[d] -= .5 * h;
          area[d][p] = aperture(face, d, h);
        }
      }
      cells([&](int, int j, int, int p) {
        double sum = 0;
        for (int d = 0; d < 3; ++d)
          sum += area[d][p] + area[d][p + stride[d]];
        if (sum < 6 && sum > 0)
          cut.push_back(p);
        solid[p] = sum < 6;
        if (j == 1)
          area[1][p] = 0;
      });
    }

    double sample(const Scalar& a, double x, double y, double z, int component) const
    {
      const bool reflect = y < (component == 1 ? 1. : .5);
      if (reflect)
        y = (component == 1 ? 2 : 1) - y;
      x = std::clamp(x, 1., sx - 2.);
      y = std::clamp(y, 1., sy - 2.);
      z = std::clamp(z, 1., sz - 2.);
      const int i = x, j = y, k = z, p = i + sx * (j + sy * k);
      x -= i;
      y -= j;
      z -= k;
      auto plane = [&](int v) {
        return (1 - y) * ((1 - x) * a[v] + x * a[v + 1]) +
          y * ((1 - x) * a[v + sx] + x * a[v + sx + 1]);
      };
      const double value = (1 - z) * plane(p) + z * plane(p + stride[2]);
      return reflect && component == 1 ? -value : value;
    }

    // Semi-Lagrangian transport on a staggered grid. Interface phi is
    // negative in water. The sphere and all face apertures remain fixed.
    void advect(double t)
    {
      const double c = dt / h;
      cells([&](int i, int j, int k, int p) {
        Vec v;
        for (int d = 0; d < 3; ++d)
          v[d] = .5 * (u[d][p] + u[d][p + stride[d]]);
        nextPhi[p] = sample(phi, i - c * v[0], j - c * v[1], k - c * v[2], -1);
        if (k == 1 || k == sz - 2 || i == sx - 2 || j == sy - 2 || i == 1)
          nextPhi[p] = centre(i, j, k)[2] + 1 - t;
        for (int d = 0; d < 3; ++d)
        {
          if (d == 1 && j == 1)
          {
            next[d][p] = 0;
            continue;
          }
          const int b = p - stride[d];
          for (int a = 0; a < 3; ++a)
          {
            v[a] = a == d
              ? u[d][p]
              : .25 * (u[a][p] + u[a][p + stride[a]] + u[a][b] + u[a][b + stride[a]]);
          }
          next[d][p] = sample(u[d], i - c * v[0], j - c * v[1], k - c * v[2], d);
        }
      });
      phi.swap(nextPhi);
      u.swap(next);
    }

    void assemble()
    {
      liquid.clear();
      cells([&](int, int, int, int p) {
        water[p] = phi[p] < 0 && distance[p] > -h;
        if (!water[p])
          pressure[p] = 0;
      });
      // Where a face crosses the free surface, put the zero pressure at
      // the interpolated interface. Use one cell at the far open boundaries.
      cells([&](int i, int j, int k, int p) {
        if (!water[p])
          return;
        double diag = 0, b = 0;
        for (int d = 0; d < 3; ++d)
        {
          for (int sign : {-1, 1})
          {
            const int a = p + sign * stride[d], f = sign < 0 ? p : a;
            const double theta = area[d][f];
            if (theta == 0)
              continue;
            const bool outer = !water[a] &&
              ((sign < 0 &&
                 (d == 0      ? i
                     : d == 1 ? j
                              : k) == 1) ||
                (sign > 0 &&
                  (d == 0      ? i == sx - 2
                      : d == 1 ? j == sy - 2
                               : k == sz - 2)));
            const double factor =
              water[a] || outer ? 1. : std::clamp(1 - phi[a] / phi[p], 1., 20.);
            jump[d][f] = factor;
            diag += theta * factor;
            b -= sign * theta * u[d][f];
          }
        }
        if (diag > 0)
        {
          liquid.push_back(p);
          rhs[p] = b;
          scale[p] = 1 / diag;
        }
        else
          pressure[p] = 0;
      });
    }

    void head()
    {
      for (int k = 0; k < sz; ++k)
      {
        const double z = centre(0, 0, k)[2];
        const double value = g * dt / h * std::max(0., depth - 1 - z);
        for (int j = 0; j < sy; ++j)
        {
          const int p = sx * (j + sy * k);
          pressure[p] = pressure[p + sx - 1] = value;
          if (j == sy - 1 || k == 0 || k == sz - 1)
            std::fill_n(pressure.begin() + p, sx, value);
        }
      }
    }

    void accelerate(double recoil)
    {
      down += g * dt - recoil;
      for (int p = 0; p < count; ++p)
      {
        if (valid[p])
          u[2][p] -= recoil;
        else
          u[2][p] = down;
        // Ghost velocities in the destination buffer are not advected.
        next[2][p] = down;
      }
    }

    void project()
    {
      // Unknown is pressure impulse divided by rho*V*dx. Enforce the
      // unilateral condition only on cells intersecting the solid.
      const double omega = 2 / (1 + 3. / side);
      for (int it = 1;; ++it)
      {
        double residual = 0;
        for (const int p : liquid)
        {
          double b = rhs[p];
          for (int d = 0; d < 3; ++d)
          {
            const int s = stride[d];
            b += area[d][p] * pressure[p - s] + area[d][p + s] * pressure[p + s];
          }
          const double change = b * scale[p] - pressure[p];
          const double dp =
            solid[p] ? std::max(-pressure[p], omega * change) : omega * change;
          pressure[p] += dp;
          residual = std::max(residual, std::abs(dp));
        }
        if (residual <= tol)
        {
          worst = std::max(worst, residual);
          iterations += it;
          break;
        }
        if (it >= 5000)
          throw std::runtime_error("Pressure iteration limit");
      }
      const double x0 = ix, z0 = iz;
      for (int p : cut)
      {
        ix += pressure[p] * (area[0][p] - area[0][p + 1]);
        iz += pressure[p] * (area[2][p] - area[2][p + stride[2]]);
        if (pressure[p] > 0)
        {
          const double x = (p % sx - .5 - side) * h;
          const double z = centre(p % sx, (p / sx) % sy, p / (sx * sy))[2];
          const double angle = std::acos(std::clamp(-z / (1 + distance[p]), -1., 1.));
          const int bin = std::min(sectors - 1, int(sectors * angle / std::acos(-1.)));
          const double weight = area[2][p] - area[2][p + stride[2]];
          verticalImpulse[bin] += pressure[p] * weight;
          projectedArea[bin] += std::abs(weight);
          rear = std::min(rear, x);
          front = std::max(front, x);
        }
      }
      Vec impulse{};
      double energy = 0;
      for (int d = 0; d < 3; ++d)
      {
        int s = stride[d];
        // Faces bordering the liquid, including upper boundary faces.
        std::fill(valid.begin(), valid.end(), 0);
        for (int p : liquid)
        {
          for (int f : {p, p + s})
          {
            if (valid[f] || area[d][f] == 0)
              continue;
            valid[f] = 1;
            const double du = jump[d][f] * (pressure[f - s] - pressure[f]);
            const double dp = area[d][f] * du / jump[d][f];
            // Subtract the imposed open-boundary impulse and its work.
            double external = 0;
            if (g > 0)
            {
              if (!water[f - s])
                external += area[d][f] * pressure[f - s];
              if (!water[f])
                external -= area[d][f] * pressure[f];
            }
            impulse[d] += dp - external;
            energy += (dp - external) * (u[d][f] + du / 2);
            u[d][f] += du;
            fastest = std::max(fastest, std::abs(u[d][f]));
          }
        }
        if (d == 1)
        {
          for (int k = 1; k < sz - 1; ++k)
          {
            for (int i = 1; i < sx - 1; ++i)
            {
              const int p = i + sx * (1 + sy * k);
              u[d][p] = 0;
              valid[p] = 1;
            }
          }
        }

        // Extend the staggered field for the next characteristics, one
        // neighbour layer at a time. Never use a dry velocity in a flux.
        for (int layer = 1; layer <= 3; ++layer)
        {
          cells([&](int, int, int, int p) {
            if (valid[p] || phi[p] > 6 * h || distance[p] < -5 * h)
              return;
            double sum = 0;
            int m = 0;
            for (int delta : stride)
            {
              for (int a : {p - delta, p + delta})
              {
                if (valid[a] && valid[a] <= layer)
                {
                  sum += u[d][a];
                  ++m;
                }
              }
            }
            if (m)
            {
              valid[p] = layer + 1;
              u[d][p] = sum / m;
            }
          });
        }
      }
      balance =
        std::max(balance, std::hypot(ix - x0 + impulse[0], iz - z0 + impulse[2]));
      growth = std::max(growth, energy);
      work += energy;
      for (int p : cut)
      {
        if (!water[p])
          continue;
        double div = 0;
        for (int d = 0; d < 3; ++d)
        {
          const int a = p + stride[d];
          div += area[d][a] * u[d][a] - area[d][p] * u[d][p];
        }
        if (pressure[p] == 0 && div > tol)
          phi[p] = std::max(phi[p], -distance[p] + dt * div);
        pressureError = std::max(pressureError, pressure[p] > 0 ? std::abs(div) : -div);
      }
    }
  };
}

int main(int argc, char** argv)
{
  if (argc != 7 && argc != 8)
    return 1;
  const auto start = std::chrono::steady_clock::now();
  const int n = std::stoi(argv[1]), steps = std::stoi(argv[2]);
  const double width = std::stod(argv[3]), tol = std::stod(argv[5]);
  const int mode = std::stoi(argv[4]);
  const bool vertical = mode != 0, drop = mode >= 2;
  if (n < 4 || steps <= 0 || width < 2 || tol <= 0 || mode < 0 || mode > 3)
    return 1;
  // For longer entries the free surface rises past the equator. Leave room
  // above the entire sphere in the translating box.
  const int samples = argc == 8 ? std::stoi(argv[7]) : 15;
  if (samples < 1 || samples > (drop ? 120 : 50))
    return 1;
  Tank tank(n, steps, width, vertical, tol, std::stod(argv[6]), samples > 15);
  // Modes 2 and 3 use the 50 mm sphere of Rabbi et al..
  // Mode 3 omits gravity as a sensitivity check.
  const double r = drop ? .025 : radius, v = drop ? 3.76 : speed;
  const double momentum = drop ? 1000 * r * r * r * v : unit;
  const double conversion = 2 * momentum * tank.h * tank.h * tank.h;
  constexpr double densityRatio = 2.29;
  const double mass = 4 * std::acos(-1.) * densityRatio / 3;
  std::ofstream fall;
  if (drop)
  {
    tank.dt = .0001 * v / (r * steps);
    tank.g = mode == 2 ? 9.81 * r / (v * v) : 0;
    fall.open("fall.csv");
    fall << "ms,depth_m,down_m_s,impulse_error_Ns\n" << std::setprecision(16);
  }
  std::ofstream bands("sectors.csv");
  bands << "ms,lower_deg,upper_deg,dIz_Ns,projected_m2\n" << std::setprecision(16);
  std::ofstream out("entry.csv");
  out << "n,steps,width,vertical,tol,ms,Ix_Ns,Iz_Ns,tilt,peak,CFL,iterations,update,"
         "contact,"
         "shift,balance,growth,work,rear_mm,front_mm,wall"
      << std::endl
      << std::setprecision(16);
  for (int k = 1; k <= samples * steps; ++k)
  {
    const double old = tank.iz;
    if (drop)
      tank.depth += tank.dt * (tank.down + tank.g * tank.dt / 2);
    tank.advect(drop ? tank.depth : k * tank.dt);
    tank.assemble();
    if (tank.g > 0)
      tank.head();
    tank.project();
    if (drop)
      tank.accelerate((tank.iz - old) * conversion / (mass * momentum));
    if (k % steps == 0)
    {
      if (drop)
      {
        const double error =
          mass * momentum * (tank.down - 1 - tank.g * k * tank.dt) + tank.iz * conversion;
        fall << k / (10. * steps) << ',' << tank.depth * r << ',' << tank.down * v << ','
             << error << '\n';
      }
      out
        << n << ',' << steps << ',' << width << ',' << vertical << ',' << tol << ','
        << k / (10. * steps) << ',' << tank.ix * conversion << ',' << tank.iz * conversion
        << ',' << std::atan2(-tank.ix, tank.iz) * 180 / std::acos(-1.) << ','
        << tank.fastest << ',' << tank.fastest * tank.dt / tank.h << ','
        << tank.iterations << ',' << tank.worst << ',' << tank.pressureError << ','
        << tank.shift << ',' << tank.balance * conversion << ','
        << tank.growth * conversion * v << ',' << tank.work * conversion * v << ','
        << tank.rear * r * 1000 << ',' << tank.front * r * 1000 << ','
        << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
        << std::endl;
      for (int j = 0; j < Tank::sectors; ++j)
      {
        bands << k / (10. * steps) << ',' << 180. * j / Tank::sectors << ','
              << 180. * (j + 1) / Tank::sectors << ','
              << conversion * tank.verticalImpulse[j] << ','
              << 2 * r * r * tank.h * tank.h * tank.projectedArea[j] / steps << '\n';
      }
      tank.verticalImpulse.fill(0);
      tank.projectedArea.fill(0);
      tank.rear = 1;
      tank.front = -1;
    }
  }
}
