/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "Entry.h"
#include <random>
#include <iomanip>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Cholesky>

#include "WaterAudit.h"

namespace FreeSurface
{
  using Entries = std::vector<Math::SparseTriplet<Real>>;

  // Initial strip and grading in radii. Use the same grading to judge
  // intentionally elongated far-field tetrahedra during repair.
  constexpr Real reach = 9, growth = 0.4;
  constexpr Real threshold = 0.12; // Q3b mean ratio for local repair.

  void limit(Sparse& weight, const std::vector<Tet>& wet, const Points& x, const Field& u)
  {
    // Reconstruct half the edge jump from the donor, limited by each
    // incident P1 slope projected along the jump. A reversed slope
    // switches to donor. Affine fields have unit slope ratio throughout.
    // Using both stars gives the same coefficient for either orientation.
    std::vector<IndexVector> star(x.size());
    std::vector<Tensor> gradients;
    gradients.reserve(wet.size());
    for (const auto& t : wet)
    {
      Tensor change;
      for (Index j = 0; j < 3; ++j)
        change.col(j) = u.col(t[j + 1]) - u.col(t[0]);
      for (Index i : t)
        star[i].push_back(gradients.size());
      gradients.push_back(change * edges(x, t).inverse());
    }
    for (Index j = 0; j < x.size(); ++j)
    {
      for (Sparse::InnerIterator f(weight, j); f; ++f)
      {
        const Index i = f.row();
        if (i <= j)
          continue;
        const Vec jump = u.col(i) - u.col(j), edge = x[i] - x[j];
        const Real square = jump.squaredNorm();
        Real slope = square;
        for (Index v : {i, j})
        {
          for (Index k : star[v])
          {
            slope = std::min(slope, jump.dot(gradients[k] * edge));
            if (slope <= 0)
              break;
          }
        }
        const Real correction = square > 0 ? std::max(Real(0), slope) / square : 1;
        f.valueRef() *= 1 - correction;
        weight.coeffRef(j, i) = f.value();
      }
    }
  }

  void recover(Sparse& weight, const std::vector<Tet>& wet, const Points& x,
    const Field& u, bool quadratic)
  {
    // Lump the element gradients onto the incoming vertices. The gradient
    // recovers any affine velocity exactly even on the boundary.
    std::vector<Tensor> gradient(x.size(), Tensor::Zero());
    Vector sum = Vector::Zero(x.size());
    for (const auto& t : wet)
    {
      const Tensor a = edges(x, t);
      const Real det = a.determinant();
      Tensor du;
      for (Index j = 0; j < 3; ++j)
        du.col(j) = u.col(t[j + 1]) - u.col(t[0]);
      const Tensor moment = det * du * a.inverse();
      for (Index i : t)
      {
        sum[i] += det;
        gradient[i] += moment;
      }
    }
    for (Index i = 0; i < x.size(); ++i)
      gradient[i] /= sum[i];

    // Compare the jump with the trapezoidal line integral of the
    // recovered gradient. Symmetric, frozen, nonnegative coefficients
    // preserve the midpoint energy inequality in the subsequent solve.
    for (Index j = 0; j < x.size(); ++j)
    {
      for (Sparse::InnerIterator f(weight, j); f; ++f)
      {
        const Index i = f.row();
        if (i <= j)
          continue;
        const Vec jump = u.col(i) - u.col(j);
        const Vec estimate = (gradient[i] + gradient[j]) * (x[i] - x[j]) / 2;
        const Real length = jump.norm();
        const Real defect =
          length > 0 ? std::min(Real(1), (jump - estimate).norm() / length) : 0;
        // Symmetry preserves pairwise momentum. Both choices are
        // nonnegative and vanish for an exactly affine incoming field.
        f.valueRef() *= quadratic ? defect * defect : defect;
        weight.coeffRef(j, i) = f.value();
      }
    }
  }

  Basin::Basin(Real spacing, Vec a, Vec b, Index seed, bool cavity, Real length,
    Real vertical, Real layer)
    : h(spacing),
      g(gravity),
      low(a),
      high(b),
      corridor(length)
  {
    // Q3e cavity grading. In the tank grade to two radii beyond the wake.
    std::mt19937 engine(seed);
    constexpr Real jitter = 0.1; // Fraction of pitch for mesh sensitivity.
    std::uniform_real_distribution<Real> perturb(-jitter, jitter);
    const auto axis = [&](Real end, Real fine, Real pitch = 0) {
      std::vector<Real> grid{0};
      const Real ceiling = cavity ? 2 * h : 2;
      while (true)
      {
        const Real step = std::min(
          ceiling, (pitch > 0 ? pitch : h) + growth * std::max(0., grid.back() - fine));
        if (cavity ? (grid.back() >= fine && end - grid.back() <= 1.35 * ceiling)
                   : (end - grid.back() < 1.5 * step))
          break;
        grid.push_back(grid.back() + step);
      }
      if (end - grid.back() > ceiling)
        grid.push_back((grid.back() + end) / 2);
      grid.push_back(end);
      if (seed)
      {
        for (Index i = 1; i + 1 < grid.size(); ++i)
          grid[i] += h * perturb(engine);
      }
      return grid;
    };
    const bool shot = high.x() > high.y();
    const bool window = corridor == b.x() && a.x() == -b.x();
    auto xs = axis(b.x(), corridor > 0 ? corridor : (shot ? reach : strip));
    if (a.x() < 0)
    {
      for (Real s : axis(-a.x(), window ? corridor : strip))
      {
        if (s > 0)
          xs.insert(xs.begin(), -s);
      }
    }
    const auto ys = axis(b.y(), strip),
               zs = axis(-a.z(), layer > 0 ? layer : strip, vertical);
    const Index layers = zs.size();
    const Index n = xs.size() * ys.size();
    Vector area = Vector::Zero(n);
    for (Real z : zs)
    {
      for (Real u : xs)
      {
        for (Real v : ys)
          x.emplace_back(u, v, -z);
      }
    }
    // Same body diagonal as the Q3e bricks, numbered from the free surface.
    for (Index i = 0; i + 1 < xs.size(); ++i)
    {
      for (Index j = 0; j + 1 < ys.size(); ++j)
      {
        const Index p = i * ys.size() + j, q = p + ys.size();
        surface.push_back({p, q, q + 1});
        surface.push_back({p, q + 1, p + 1});
        for (Index k = 1; k < layers; ++k)
        {
          std::array<Integer, 3> stride{-Integer(n), 1, Integer(ys.size())};
          do
          {
            Tet t{p + k * n};
            for (Index r = 0; r < 3; ++r)
              t[r + 1] = t[r] + stride[r];
            if (edges(x, t).determinant() < 0)
              std::swap(t[1], t[2]);
            wet.push_back(t);
          } while (std::next_permutation(stride.begin(), stride.end()));
        }
      }
    }
    for (auto f : surface)
    {
      const Vec N = (x[f[1]] - x[f[0]]).cross(x[f[2]] - x[f[0]]);
      for (Index i : f)
        area[i] += N.z() / 6;
    }
    velocity = Field::Zero(3, x.size());
    if (cavity)
    {
      Vector gaussian(n);
      for (Index i = 0; i < n; ++i)
        gaussian[i] = std::exp(-x[i].squaredNorm() / 2);
      const Real offset = area.dot(gaussian) / area.sum();
      for (Index i = 0; i < x.size(); ++i)
      {
        x[i].z() += (1 - x[i].z() / low.z()) * (offset - gaussian[i % n]) / (1 - offset);
        const Vec q = x[i] - Vec(0, 0, 0.3);
        velocity.col(i) = 4 * 1.3 * 1.3 * q / (wave * std::pow(q.norm(), 3));
        for (Index j = 0; j < 3; ++j)
        {
          if (fixed(i, j))
            velocity(j, i) = 0;
        }
      }
    }
    ledger << "step,near,crown,wake,bulk,mixing,correction,contraction,remesh,remeshCap,"
              "total,crestArea,crestMove,crestCount,backtracks,gapRetries\n"
           << std::setprecision(16);
    reactions << "step,i,j,k,x,z,area,normal,ix,iz,offset,relative,work,exactOld,skinX,"
                 "skinY,skinZ,nx,ny,nz\n"
              << std::setprecision(16);
    leaks << "step,i,j,k,solid_face,gap_m,penetration_m\n" << std::setprecision(16);
    quality = 1;
    fits = 0;
    repair = 0;
    coverage = 0;
    transfer = defect = torque = shift = swept = penetration = contactArea = 0;
    measure();
  }

  void Basin::measure()
  {
    mass = Vector::Zero(x.size());
    minimum = std::numeric_limits<Real>::max();
    depth = 0;
    mobile.clear();
    for (const auto& f : surface)
    {
      for (Index i : f)
      {
        mobile.insert(i);
        depth = std::max(depth, -x[i].z());
      }
    }

    for (const auto& t : wet)
    {
      const Real det = edges(x, t).determinant();
      if (!(det > 0))
      {
        Alert::Exception() << "Inverted water element " << det << " at "
                           << x[t[0]].transpose() << " " << x[t[1]].transpose() << " "
                           << x[t[2]].transpose() << " " << x[t[3]].transpose()
                           << Alert::Raise;
      }
      minimum = std::min(minimum, det);
      for (Index i : t)
        mass[i] += rho * det / 24;
    }
  }

  Vec Basin::moment() const
  {
    // Accumulate before subtracting the large stationary tank moment.
    Eigen::Matrix<long double, 3, 1> sum = Eigen::Matrix<long double, 3, 1>::Zero();
    for (Index i = 0; i < x.size(); ++i)
      sum += (mass[i] * x[i]).cast<long double>();
    return sum.cast<Real>();
  }

  Real Basin::angular() const
  {
    Real sum = 0;
    for (Index i = 0; i < x.size(); ++i)
      sum += mass[i] * (x[i].z() * velocity(0, i) - x[i].x() * velocity(2, i));
    return sum;
  }

  void Basin::move(Real dt, const Vector& pressure, const Field& gradient, Real excess)
  {
    ++interval;
    const Index n = x.size();
    const Real initial = kinetic(velocity), spin = angular() - couple;
    const Vec impulse = velocity * mass;
    const Points start = x;
    const Vector old = mass;
    // Relax the interior velocity on the tetrahedral edge graph.
    Entries entries;
    for (const auto& t : wet)
    {
      for (Index i : t)
      {
        for (Index j : t)
        {
          if (i != j)
            entries.emplace_back(i, j, 1 / (x[i] - x[j]).squaredNorm());
        }
      }
    }
    Sparse W(n, n);
    W.setFromTriplets(entries.begin(), entries.end());
    const Vector weights = W * Vector::Ones(n);
    Field motion = velocity;
    // Grade the target positions, keeping the column connectivity and
    // unit slope outside the band. At the centre the slope is 1/2.
    const auto column = [&](Index i) {
      Vec target = (*columns)[i];
      if (followFront && obstacle)
      {
        const Real z = std::clamp(obstacle->z(), Real(0), Real(1));
        const Real front = obstacle->x() + std::sqrt(1 - z * z) / 2;
        const Real d = target.x() - front;
        constexpr Real band = 1.5;
        const Real w = std::max(Real(0), 1 - d * d / (band * band));
        target.x() -= d * w * w / 2;
      }
      return target;
    };
    if (columns && layered)
    {
      // Interior mesh motion is arbitrary in ALE. Initialize the
      // harmonic extension by relaxing drift relative to a vertically
      // stretched copy of the still mesh, without moving the bottom.
      // The top plane is numbered first and all planes have its stride.
      for (Index i = mobile.size(); i < n; ++i)
      {
        Vec target = column(i);
        target.z() += (1 - target.z() / low.z()) * x[i % mobile.size()].z();
        motion.col(i) = speedScale / h * (target - x[i]);
      }
    }
    // The tangential surface velocity is free. Use the minimum speed
    // satisfying the normal condition in the slip-wall tangent space.
    Field normal = Field::Zero(3, n), centre = Field::Zero(3, n);
    Vector count = Vector::Zero(n), area = count;
    for (const auto& f : surface)
    {
      const Vec a = (x[f[1]] - x[f[0]]).cross(x[f[2]] - x[f[0]]);
      for (Index i : f)
      {
        normal.col(i) += a;
        area[i] += a.norm();
        if (!obstacle)
        {
          centre.col(i) += x[f[0]] + x[f[1]] + x[f[2]] - 3 * x[i];
          count[i] += 2;
          continue;
        }
        for (Index j : f)
        {
          if (i == j)
            continue;
          if (obstacle &&
            ((fixed(i, 0) && x[j].x() != x[i].x()) ||
              (fixed(i, 1) && x[j].y() != x[i].y())))
            continue;
          centre.col(i) += x[j] - x[i];
          count[i] += 1;
        }
      }
    }
    Field crest = Field::Zero(3, n);
    for (Index i : mobile)
    {
      const Real coherence = normal.col(i).norm() / area[i];
      for (Index j = 0; j < 3; ++j)
      {
        if (fixed(i, j))
          normal(j, i) = 0;
      }
      normal.col(i).normalize();
      // Relax towards the one-ring centroid on a shear travel time of h.
      const Vec mean = centre.col(i) / std::max(count[i], Real(1));
      Vec slide = centre.col(i) / (h * std::max(count[i], Real(1)));
      if (obstacle)
        slide = mean / h;
      constexpr Real nearRate =
        6; // Heuristic acceleration of tangential smoothing near contact.
      if (obstacle && held.count(i))
        slide *= nearRate;
      if (columns)
      {
        // A material vertex carried along with the ball can reach the
        // outlet in reference coordinates while still touching steel.
        // Relax horizontal drift in one pitch of travel. Project this
        // mesh speed into the tangent plane in the expression below.
        slide = speedScale / h * (column(i) - x[i]);
        slide.z() = 0;
        if (meridian && obstacle && !solid)
        {
          // In the symmetry plane t = (nz,0,-nx) points along increasing
          // surface arc length. Projecting the horizontal slip relative
          // to the body gives nz * slip along t, which stalls at a vertical
          // face and reverses on overhangs. Restore the missing component.
          // Off the plane the unnormalised tangent vanishes continuously
          // at a lateral normal. This adds no normal mesh velocity.
          const Vec axis = normal.col(i);
          const Vec tangent(axis.z(), 0, -axis.x());
          slide += (1 - axis.z()) * (slide.x() - travel.x() / dt) * tangent;
        }
      }
      // In the material limit the tangential and normal components
      // both follow the water before rounding and mesh repair.
      if (!materialSurface)
      {
        motion.col(i) =
          slide + normal.col(i) * normal.col(i).dot(velocity.col(i) - slide);
      }
      // A folded one-ring no longer resolves a normal. Round such
      // crests towards the ring centroid, keeping all the water.
      // Heuristic cutoffs on area-vector coherence and one-step relaxation.
      constexpr Real folded = 0.9, fraction = 0.35;
      if (obstacle && coherence < folded)
      {
        crest.col(i) = rounding * std::min(fraction, 2 * (folded - coherence)) * mean;
        // For each vertex, the gradient of enclosed volume is the
        // area-weighted incident normal divided by three. Restrict its
        // wall-tangent projection to zero work on the smoothing increment.
        if (tangentCrest)
          crest.col(i) -= normal.col(i) * normal.col(i).dot(crest.col(i));
        motion.col(i) += crest.col(i) / dt;
        for (Index d = 0; d < 3; ++d)
        {
          if (fixed(i, d))
            crest(d, i) = 0;
        }
      }
    }
    constexpr Index sweeps =
      6; // Local harmonic extension, initialized with the bulk flow.
    for (Index k = 0; k < sweeps; ++k)
    {
      const Field average = (motion * W) * weights.cwiseInverse().asDiagonal();
      for (Index i = 0; i < n; ++i)
      {
        if (!mobile.count(i))
          motion.col(i) = average.col(i);
        for (Index j = 0; j < 3; ++j)
        {
          if (fixed(i, j))
            motion(j, i) = 0;
        }
      }
    }
    for (Index i = 0; i < n; ++i)
      x[i] += dt * motion.col(i);
    Real crestArea = 0;
    Index crests = 0;
    for (Index i : mobile)
      crests += crest.col(i).squaredNorm() > 0;
    for (const auto& f : surface)
    {
      const Vec a = x[f[1]] - x[f[0]], b = x[f[2]] - x[f[0]];
      const Vec c = a - crest.col(f[1]) + crest.col(f[0]),
                d = b - crest.col(f[2]) + crest.col(f[0]);
      crestArea += (a.cross(b).norm() - c.cross(d).norm()) / 2;
    }
    // Graded tensor-product cells in the far field are intentionally
    // anisotropic. Judge them relative to their directional pitches.
    const auto grading = [&](const Tet& t) {
      if (low.x() == 0 && !quadrant)
        return Real(1);
      const Vec p = (x[t[0]] + x[t[1]] + x[t[2]] + x[t[3]]) / 4;
      const Real right = corridor > 0 ? corridor : (high.x() > high.y() ? reach : strip);
      const Real left = corridor == high.x() && low.x() == -high.x() ? corridor : strip;
      const Real distance =
        std::max({Real(0), p.x() - right, -left - p.x(), p.y() - strip, -strip - p.z()});
      const Real factor = h / std::min(Real(2), h + growth * distance);
      if (!referenceShape)
        return factor;
      // Mean ratio relative to a chain tetrahedron in a unit cube,
      // whose determinant is one and six squared edge lengths sum to ten.
      const Tensor A = edges(*columns, t);
      const Real sum = 4 * A.squaredNorm() - A.rowwise().sum().squaredNorm();
      constexpr Real cubeEdges = 10;
      return std::min(factor, cubeEdges * std::pow(A.determinant(), 2. / 3) / sum);
    };
    // Lift small altitudes before a local MMG repair. Change only
    // interior coordinates and wall tangents. Use the signed volume
    // derivative with the edge scale held at its current value.
    const Real shape = obstacle ? 0.32 : 0.18; // Aim above the 0.12 MMG trigger.
    constexpr Real qualitySlack = 1.e-3; // Relative tolerance on the target determinant.
    constexpr Real wallGap = gapTolerance / 100; // Leave room for the moment correction.
    const Points free = x;
    if (audit)
      audit->transport(*this, start, dt, crest);
    const Index passes =
      obstacle ? 64 : 6; // Contact and signed volumes alternate locally.
    // The oriented one-ring edges give the gradient of enclosed
    // volume at each vertex. Re-evaluate it on the moving surface.
    std::vector<std::vector<std::array<Index, 2>>> fan;
    if (surfaceRepair)
    {
      fan.resize(n);
      for (const auto& f : surface)
      {
        for (Index i = 0; i < 3; ++i)
          fan[f[i]].push_back({f[(i + 1) % 3], f[(i + 2) % 3]});
      }
    }
    const auto relax = [&]() {
      for (Index pass = 0; pass < passes; ++pass)
      {
        bool changed = false;
        for (const auto& t : wet)
        {
          const Tensor A = edges(x, t);
          const Real det = A.determinant();
          const Real sum = 4 * A.squaredNorm() - A.rowwise().sum().squaredNorm();
          const Real scale = shape * sum / 12;
          if (det >= 2 * scale * std::sqrt(scale))
            continue;
          const Real goal = 2 * scale * std::sqrt(scale) * std::pow(grading(t), 1.5);
          if (obstacle && det >= goal * (1 - qualitySlack))
            continue;
          Math::FixedSizeMatrix<Real, 3, 4> B;
          for (Index i = 0; i < 3; ++i)
            B.col(i + 1) = A.col((i + 1) % 3).cross(A.col((i + 2) % 3));
          B.col(0) = -B.rightCols<3>().rowwise().sum();
          if (obstacle)
          {
            const Vec c = (x[t[0]] + x[t[1]] + x[t[2]] + x[t[3]]) / 4;
            for (Index i = 0; i < 4; ++i)
              B.col(i) -= 12 * goal / sum * (x[t[i]] - c);
          }
          for (Index i = 0; i < 4; ++i)
          {
            if (mobile.count(t[i]))
            {
              if (pass < 2 || !obstacle)
                B.col(i).setZero();
              else
              {
                Vec axis = normal.col(t[i]);
                const Vec r = x[t[i]] - *obstacle;
                if (surfaceRepair)
                {
                  axis.setZero();
                  for (const auto& edge : fan[t[i]])
                    axis += (x[edge[0]] - x[t[i]]).cross(x[edge[1]] - x[t[i]]);
                }
                else if (!solid && r.norm() < 1 + h)
                  axis = r;
                for (Index j = 0; j < 3; ++j)
                {
                  if (fixed(t[i], j))
                    axis[j] = 0;
                }
                if (surfaceRepair && axis.squaredNorm() == 0)
                {
                  B.col(i).setZero();
                  continue;
                }
                axis.normalize();
                // Allow normal relaxation on an unresolved surface star
                // only after the tangential sweeps have stalled.
                if (pass < 8 || tangentialRepair || surfaceRepair)
                  B.col(i) -= axis * axis.dot(B.col(i));
              }
            }
            for (Index j = 0; j < 3; ++j)
            {
              if (fixed(t[i], j))
                B(j, i) = 0;
            }
          }
          if (B.squaredNorm() == 0)
            continue;
          const Real step = std::min((goal - det) / B.squaredNorm(), h / (8 * B.norm()));
          for (Index i = 0; i < 4; ++i)
            x[t[i]] += step * B.col(i);
          changed = true;
        }
        if (obstacle)
          changed |= check(start, Gap::Project) > h * wallGap;
        if (!changed)
          break;
      }
    };
    relax();
    if (audit)
      audit->shape(*this, "relax", x);
    // A pinched free edge can defeat even the normal relaxation.
    // Backtrack only the endangered stars. The flux below uses the
    // achieved displacement, including this change of mesh velocity.
    Index backtracks = 0;
    IndexSet protect;
    // At a descending front, restoring a vertex to its previous
    // position can put it inside the advanced sphere. Rigidly carry
    // the near field and taper that translation to zero at the walls.
    // This changes only the fallback geometry. The actual displacement
    // still enters the conservative mass flux.
    Points carried;
    const auto anchor = [&]() -> const Points& {
      if (!movingRetreat || solid || !obstacle)
        return start;
      if (carried.empty())
      {
        carried = start;
        const Vec centre = *obstacle - travel;
        for (Index i = 0; i < n; ++i)
        {
          const Real d = (start[i] - centre).norm();
          const Real s = std::clamp(2.5 - d, Real(0), Real(1));
          for (Index j = 0; j < 3; ++j)
          {
            if (!fixed(i, j))
              carried[i][j] += s * s * (3 - 2 * s) * travel[j];
          }
        }
      }
      return carried;
    };
    const auto retreat = [&](IndexSet cut) {
      constexpr Index limit = 24; // Bisections of a displacement.
      for (Index j = 0; j < limit; ++j)
      {
        // A positive determinant alone cannot prevent remote parts of
        // a sheet meeting. Keep the affected triangles at the fallback
        // positions for this step, including during moment correction.
        protect.insert(cut.begin(), cut.end());
        for (const auto& t : wet)
        {
          const Tensor A = edges(x, t);
          const Real sum = 4 * A.squaredNorm() - A.rowwise().sum().squaredNorm();
          const Real scale = threshold * grading(t) * sum / 12;
          if (A.determinant() <
            std::min(edges(start, t).determinant() / 2, 2 * scale * std::sqrt(scale)))
            cut.insert(t.begin(), t.end());
        }
        if (cut.empty())
          break;
        ++backtracks;
        const auto& base = anchor();
        for (Index i : cut)
          x[i] = protect.count(i) ? base[i] : Vec((base[i] + x[i]) / 2);
        cut = crossings();
      }
    };
    if (obstacle)
      retreat(crossings());
    if (audit)
      audit->shape(*this, "retreat", x);
    repair = 0;
    shift = 0;
    // Newton correction of the surface moments. The shape derivative
    // of int_K (1,x) is the P1 trace of (1,x) times the normal speed.
    using Four = Math::FixedSizeMatrix<Real, 4, 1>;
    using Map = Math::FixedSizeMatrix<Real, 4, 3>;
    constexpr Index iterations = 48; // Include retries after local mesh repair.
    Index retries = 0;
    bool limited = obstacle && !height && !held.empty();
    constexpr Real tolerance = 5.e-12; // Mass and first moments in scaled units.
    for (Index pass = 0;; ++pass)
    {
      if ((movingRetreat || meridian) && obstacle && !solid)
      {
        // Projecting an overlap after moment correction can invalidate
        // the adjacent cell. Approach the carried mesh from the trial
        // side until the recovered star has positive volume again.
        const auto inverted = [&](const Tet& t) {
          return !(edges(x, t).determinant() > 0);
        };
        if (std::ranges::any_of(wet, inverted))
        {
          // Arc motion already records the rigid displacement. Use it as
          // an anchor only if ordinary retreat or gap correction left an
          // inversion. Keep the original anchor for every other operation.
          const bool previous = movingRetreat;
          movingRetreat = true;
          retreat(crossings());
          if (std::ranges::any_of(wet, inverted))
          {
            const auto& base = anchor();
            for (Index k = 0; k < 24 && std::ranges::any_of(wet, inverted); ++k)
            {
              for (Index i = 0; i < n; ++i)
                x[i] = (base[i] + x[i]) / 2;
              ++backtracks;
            }
          }
          movingRetreat = previous;
        }
      }
      measure();
      Four error;
      // Accumulate the change directly. In a long tank a single ulp
      // of the absolute first moment can exceed the requested tolerance.
      error << 0, dt * impulse;
      for (Index i = 0; i < n; ++i)
      {
        const Real change = old[i] - mass[i];
        error[0] += change;
        error.tail<3>() += change * start[i] + mass[i] * (start[i] - x[i]);
      }
      if (obstacle && height)
        error[3] -= swept;
      if (error.head<3>().cwiseAbs().maxCoeff() <= tolerance &&
        (std::abs(error[3]) <= tolerance || limited))
      {
        // Backtracking and moment correction can reopen an overlap. Project
        // only a failed endpoint, then recompute mass and the moment residual.
        if (obstacle && pass < iterations &&
          check(start, Gap::Measure) > gapTolerance * h)
        {
          ++retries;
          for (Index j = 0; j < passes; ++j)
          {
            if (check(start, Gap::Project) <= wallGap * h)
              break;
          }
          // A projection alone can invert the star of a pinned edge.
          // Repeat the coupled repair before re-evaluating the moments.
          if (std::ranges::any_of(
                wet, [&](const Tet& t) { return edges(x, t).determinant() <= 0; }))
            relax();
          continue;
        }
        if (obstacle)
        {
          auto cut = crossings();
          if (!cut.empty())
          {
            if (pass == iterations)
              Alert::Exception() << "Free surface crossing." << Alert::Raise;
            retreat(std::move(cut));
            continue;
          }
        }
        swept = -error[3];
        break;
      }
      if (pass == iterations)
      {
        Alert::Exception() << "Surface moment residual " << error.transpose()
                           << Alert::Raise;
      }
      IndexMap<Map> J;
      for (const auto& f : surface)
      {
        const Vec a = (x[f[1]] - x[f[0]]).cross(x[f[2]] - x[f[0]]) * (rho / 6);
        for (Index i : f)
        {
          if (held.count(i) || protect.count(i))
            continue;
          Four mean;
          mean << 1, (x[f[0]] + x[f[1]] + x[f[2]] + x[i]) / 4;
          J.try_emplace(i, Map::Zero()).first->second += mean * a.transpose();
        }
      }
      Tensor gram = Tensor::Zero();
      Math::FixedSizeMatrix<Real, 4, 4> full = Math::FixedSizeMatrix<Real, 4, 4>::Zero();
      for (auto& [i, B] : J)
      {
        for (Index j = 0; j < 3; ++j)
        {
          if (fixed(i, j))
            B.col(j).setZero();
        }
        full += B * B.transpose() / mass[i];
      }
      Four alpha = Four::Zero();
      gram = full.topLeftCorner<3, 3>();
      alpha.head<3>() = gram.ldlt().solve(error.head<3>());
      // The height moment has zero derivative on a flat interface.
      // Carry any unattainable residual into the next moving domain.
      if (!obstacle)
        alpha = full.ldlt().solve(error);
      else if (!limited && full(3, 3) > tolerance)
      {
        const Four height = full.ldlt().solve(error) - alpha;
        Real peak = 0;
        for (const auto& [i, B] : J)
          peak = std::max(peak, (B.transpose() * height).norm() / mass[i]);
        constexpr Real bound = 0.02; // Extra normal displacement in pitches.
        if (peak > bound * h || pass >= 3)
        {
          if (peak > bound * h && pass == 0)
            alpha += (bound * h / peak) * height;
          limited = true;
        }
        else
          alpha += height;
      }
      else
        limited = true;
      const Points saved = x;
      for (const auto& [i, B] : J)
      {
        const Vec dx = B.transpose() * alpha / mass[i];
        shift = std::max(shift, dx.norm());
        x[i] += dx;
      }
      if (obstacle)
      {
        // Do not repair a mass residual at the cost of a new sliver.
        // Retry with endangered surface nodes excluded.
        bool reject = false;
        for (const auto& t : wet)
        {
          if (edges(x, t).determinant() < edges(saved, t).determinant() / 2)
          {
            protect.insert(t.begin(), t.end());
            reject = true;
          }
        }
        if (reject)
        {
          x = saved;
          limited = true;
        }
      }
    }
    for (Index i : mobile)
      repair = std::max(repair, (x[i] - free[i]).norm());
    penetration = std::max(penetration, check(start, Gap::Record));
    if (penetration > gapTolerance * h)
      Alert::Exception() << "Gap after transport " << penetration << Alert::Raise;
    if (audit)
      audit->shape(*this, "volume", x);
    // A positive (i,j) entry sends mass from j to i. Use the same
    // pressure subscale as the continuity equation.
    entries.clear();
    for (const auto& t : wet)
    {
      const Tensor A = edges(start, t);
      const Tensor G = A.inverse().transpose();
      const Real volume = A.determinant() / 6;
      Vec relative = Vec::Zero(), dp;
      for (Index j = 0; j < 3; ++j)
        dp[j] = pressure[t[j + 1]] - pressure[t[0]];
      for (Index i : t)
      {
        relative += (rho * (velocity.col(i) - (x[i] - start[i]) / dt) +
                      subscale * gradient.col(i)) /
          4;
      }
      relative -= subscale * (G * dp);
      const Vec b = dt * volume / 4 * G.transpose() * relative;
      const std::array<Real, 4> r{-b.sum(), b[0], b[1], b[2]};
      if (integrateFlux)
      {
        // For affine a on a tetrahedron, int phi_j a equals
        // V/4 (mean(a) + (a_j - mean(a))/5). Antisymmetrize the
        // correction. Its row sums vanish by partition of unity.
        using Basis = Math::FixedSizeMatrix<Real, 3, 4>;
        Basis shape, deviation;
        shape.rightCols<3>() = G;
        shape.col(0) = -G.rowwise().sum();
        const Vec mean = relative + subscale * (G * dp);
        for (Index i = 0; i < 4; ++i)
        {
          const Index v = t[i];
          deviation.col(i) = rho * (velocity.col(v) - (x[v] - start[v]) / dt) +
            subscale * gradient.col(v) - mean;
        }
        const Math::FixedSizeMatrix<Real, 4, 4> d =
          dt * volume / 20 * shape.transpose() * deviation;
        for (Index i = 1; i < 4; ++i)
        {
          for (Index j = 0; j < i; ++j)
            entries.emplace_back(t[i], t[j], r[i] - r[j] + (d(i, j) - d(j, i)));
        }
      }
      else
      {
        for (Index i = 1; i < 4; ++i)
        {
          for (Index j = 0; j < i; ++j)
            entries.emplace_back(t[i], t[j], r[i] - r[j]);
        }
      }
    }
    Sparse F(n, n);
    F.setFromTriplets(entries.begin(), entries.end());
    F -= Sparse(F.transpose());
    // Least weighted change of edge fluxes for the finite displacement.
    // Ground one potential. The omitted equation follows from total mass.
    Sparse L = Sparse(weights.asDiagonal()) - W;
    L.coeffRef(0, 0) += weights[0];
    const Vector rhs = mass - old - F * Vector::Ones(n);
    Eigen::ConjugateGradient<Sparse, Eigen::Lower | Eigen::Upper> cg(L);
    constexpr Real residual = 1.e-10; // Relative tolerance for the graph potential.
    cg.setTolerance(residual);
    const Vector potential = cg.solve(rhs);
    F += Sparse(potential.asDiagonal() * W) - Sparse(W * potential.asDiagonal());
    const Vector incoming = F * Vector::Ones(n);
    defect = (old + incoming - mass).cwiseAbs().maxCoeff();
    constexpr Real continuity = 1.e-10; // Maximum nodal defect in rho_s R^3 units.
    if (!(defect < continuity))
      Alert::Exception() << "Mass flux residual " << defect << Alert::Raise;
    Vector mixing = Vector::Zero(n);
    if (!flux)
    {
      F.prune([](Index, Index, Real value) { return value > 0; });
      const Vector out = F.transpose() * Vector::Ones(x.size());
      const Index parts =
        std::max(Real(1), std::ceil(out.cwiseQuotient(old.cwiseMin(mass)).maxCoeff()));
      for (Index k = 0; k < parts; ++k)
      {
        const Real s = Real(k) / parts;
        const Vector remaining = (1 - s) * old + s * mass - out / parts;
        const Field added = (F * velocity.transpose()).transpose() / parts;
        const Field before = velocity;
        velocity = (velocity * remaining.asDiagonal() + added) *
          (remaining + (out + incoming) / parts).cwiseInverse().asDiagonal();
        for (Index j = 0; j < n; ++j)
        {
          mixing[j] += remaining[j] * (before.col(j) - velocity.col(j)).squaredNorm() / 2;
          for (Sparse::InnerIterator f(F, j); f; ++f)
          {
            mixing[f.row()] += f.value() *
              (before.col(j) - velocity.col(f.row())).squaredNorm() / (2 * parts);
          }
        }
      }
    }
    else
    {
      // The square-root mass average v satisfies the exact product rule
      // dK = v.dp - |v|^2 dm/2. Skew transport then preserves energy.
      const Vector root = (old.array() * mass.array()).sqrt();
      const Vector diagonal = mass + old + 2 * root;
      Sparse system = Sparse(diagonal.asDiagonal()) - F;
      Sparse weight = F.cwiseAbs();
      if (recovered)
        recover(weight, wet, start, velocity, quadraticDiffusion);
      else if (minmod)
        limit(weight, wet, start, velocity);
      else
        weight *= *flux;
      if (minmod || recovered || *flux > 0)
      {
        const Vector sum = weight * Vector::Ones(n);
        system += Sparse(sum.asDiagonal()) - weight;
      }
      Eigen::BiCGSTAB<Sparse> solver(system);
      constexpr Real transport =
        1.e-12; // Relative residual for the kinetic product rule.
      solver.setTolerance(transport);
      Field average(3, n);
      for (Index d = 0; d < 3; ++d)
      {
        const Vector rhs = 2 * (old + root).cwiseProduct(velocity.row(d).transpose());
        average.row(d) =
          solver.solveWithGuess(rhs, velocity.row(d).transpose()).transpose();
        if (solver.info() != Eigen::Success)
          Alert::Exception() << "Central mass flux solve failed." << Alert::Raise;
      }
      for (Index j = 0; j < n; ++j)
      {
        for (Sparse::InnerIterator f(F, j); f; ++f)
        {
          if (f.value() > 0)
          {
            mixing[f.row()] += weight.coeff(f.row(), j) *
              (average.col(j) - average.col(f.row())).squaredNorm() / 2;
          }
        }
      }
      velocity = average + (average - velocity) * (root.cwiseQuotient(mass)).asDiagonal();
    }
    std::array<Real, 4> regions{};
    for (Index i = 0; i < n; ++i)
    {
      const bool near = obstacle && contactArea > 0 && (start[i] - *obstacle).norm() <= 2;
      regions[near ? 0 : start[i].z() > 0 ? 1 : mobile.count(i) ? 2 : 3] += mixing[i];
    }
    contraction = 0;
    const Real mixed = kinetic(velocity);
    if (audit)
    {
      audit->record(*this, "donor");
      audit->mix(*this, mixing);
    }
    // Bound the combined work of the velocity projection and transfer.
    // Charge positive work only once, including any loss from mixing.
    balance(impulse, spin, initial - excess);
    const Real balanced = kinetic(velocity), cap = contraction;
    if (audit)
      audit->record(*this, "balanced");
    quality = 1;
    IndexVector bad;
    for (Index k = 0; k < wet.size(); ++k)
    {
      const auto& t = wet[k];
      Real sum = 0;
      for (Index i = 1; i < 4; ++i)
      {
        for (Index j = 0; j < i; ++j)
          sum += (x[t[i]] - x[t[j]]).squaredNorm();
      }
      const Real q = 12 * std::pow(edges(x, t).determinant() / 2, 2. / 3) / sum;
      quality = std::min(quality, q);
      if (q < threshold && q < threshold * grading(t))
        bad.push_back(k);
    }
    if (audit)
      audit->select(*this, bad);
    if (!bad.empty())
    {
      // The window transfers whole columns. Retain the column topology
      // after relaxation and backtracking. The determinant and gap tests
      // above still gate acceptance. Log every missed MMG repair.
      if (quadrant || gradedTank || (corridor == high.x() && low.x() == -high.x()))
      {
        std::ofstream("quality.csv", std::ios::app)
          << interval << ',' << bad.size() << ',' << quality << '\n';
      }
      else
        remesh(bad);
    }
    if (audit)
      audit->record(*this, "end");
    transfer = kinetic(velocity) - initial;
    const Real unit = shear * radius * radius * radius;
    ledger << interval;
    for (Real loss : regions)
      ledger << ',' << loss * unit;
    ledger << ',' << (initial - mixed) * unit << ',' << (mixed - balanced - cap) * unit
           << ',' << cap * unit << ','
           << (balanced - kinetic(velocity) - contraction + cap) * unit << ','
           << (contraction - cap) * unit << ',' << -transfer * unit << ','
           << crestArea * surfaceTension * unit << ','
           << crest.colwise().norm().maxCoeff() * radius << ',' << crests << ','
           << backtracks << ',' << retries << std::endl;
  }

  void Basin::balance(const Vec& impulse, Real spin, Real budget)
  {
    velocity.colwise() += (impulse - velocity * mass) / mass.sum();
    torque = angular() - spin;
    const Vec centre = moment() / mass.sum();
    Real inertia = 0;
    for (Index i = 0; i < x.size(); ++i)
      inertia += mass[i] * Vec::UnitY().cross(x[i] - centre).squaredNorm();
    for (Index i = 0; i < x.size(); ++i)
      velocity.col(i) -= torque / inertia * Vec::UnitY().cross(x[i] - centre);
    if (kinetic(velocity) > budget)
    {
      contraction += kinetic(velocity) - budget;
      Field base(3, x.size());
      const Real rotation = (spin - Vec::UnitY().cross(centre).dot(impulse)) / inertia;
      for (Index i = 0; i < x.size(); ++i)
        base.col(i) = impulse / mass.sum() + rotation * Vec::UnitY().cross(x[i] - centre);
      const Real room = budget - kinetic(base);
      constexpr Real roundoff =
        1.e-11; // Same absolute allowance in joules as Reconstruction.
      if (room < -roundoff / (shear * radius * radius * radius))
        Alert::Exception() << "Infeasible transfer energy." << Alert::Raise;
      const Real scale = std::sqrt(std::max(Real(0), room) / kinetic(velocity - base));
      velocity = base + std::min(scale, Real(1)) * (velocity - base);
    }
  }
}
