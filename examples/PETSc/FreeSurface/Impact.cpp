/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "Impact.h"
#include "WetPatch.h"
#include <iomanip>

#include "WaterAudit.h"

namespace FreeSurface
{
  Vector Impact::pressure(const Vector& rhs) const
  {
    if (!m_iterative)
      return m_solver.solve(rhs);
    const Vector result = m_cg.solve(rhs);
    if (m_cg.info() != Eigen::Success)
      Alert::Exception() << "Pressure iteration failed." << Alert::Raise;
    return result;
  }

  Impact::Impact(Basin& pool, Real dt)
    : step(dt),
      m_pool(pool)
  {
    using Entries = std::vector<Math::SparseTriplet<Real>>;
    const Index n = pool.x.size();
    const auto& x = pool.x;
    const auto& mass = pool.mass;
    Entries laplace;
    std::array<Entries, 3> divergence;
    for (const auto& t : pool.wet)
    {
      const Tensor A = edges(x, t);
      const Real volume = A.determinant() / 6;
      Math::FixedSizeMatrix<Real, 3, 4> G;
      G.rightCols<3>() = A.inverse().transpose();
      G.col(0) = -G.rightCols<3>().rowwise().sum();
      for (Index i = 0; i < 4; ++i)
      {
        for (Index j = 0; j < 4; ++j)
        {
          laplace.emplace_back(t[i], t[j], volume * G.col(i).dot(G.col(j)));
          for (Index k = 0; k < 3; ++k)
            divergence[k].emplace_back(t[i], t[j], volume * G(k, j) / 4);
        }
      }
    }
    Sparse L(n, n);
    L.setFromTriplets(laplace.begin(), laplace.end());
    // Surface energy. Remove boundary conormals so a flat,
    // open free surface exerts no spurious contact force.
    Entries surface;
    Field load = Field::Zero(3, n);
    UnorderedMap<std::array<Index, 2>, Vec> boundary;
    for (Tri f : pool.surface)
    {
      const Vec N = (x[f[1]] - x[f[0]]).cross(x[f[2]] - x[f[0]]);
      const Real a = N.norm() / 2;
      Tensor G;
      for (Index j = 0; j < 3; ++j)
      {
        const Index i = f[(j + 1) % 3], k = f[(j + 2) % 3];
        G.col(j) = N.cross(x[k] - x[i]) / N.squaredNorm();
        load.col(f[j]) -= pool.surfaceTension * dt * a * G.col(j);
        std::array<Index, 2> edge{std::min(i, k), std::max(i, k)};
        if (!boundary.erase(edge))
          boundary.emplace(edge, -pool.surfaceTension * dt * a * G.col(j));
      }
      for (Index i = 0; i < 3; ++i)
      {
        for (Index j = 0; j < 3; ++j)
          surface.emplace_back(f[i], f[j], a * G.col(i).dot(G.col(j)));
      }
    }
    for (const auto& [edge, f] : boundary)
    {
      for (Index i : edge)
        load.col(i) += f;
    }
    Sparse T(n, n);
    T.setFromTriplets(surface.begin(), surface.end());
    Sparse K = dt * pool.waterViscosity * L + (dt * dt * pool.surfaceTension) * T;
    // Explicit viscosity and capillarity on the moving mesh.
    m_predictor =
      pool.velocity + (load - pool.velocity * K) * mass.cwiseInverse().asDiagonal();
    support = load.rowwise().sum();
    moment = 0;
    m_predictor.row(2).array() -= pool.g * dt;
    // Orthogonal subscales. The pressure-gradient variance vanishes
    // identically on affine fields, including the hydrostatic head.
    Sparse A = pool.subscale * (L / rho);
    Vector b = Vector::Zero(n);
    for (Index j = 0; j < 3; ++j)
    {
      auto& D = m_div[j];
      D.resize(n, n);
      D.setFromTriplets(divergence[j].begin(), divergence[j].end());
      const Vector all = mass.cwiseInverse();
      Vector inverse = all, u = m_predictor.row(j).transpose();
      for (Index i = 0; i < n; ++i)
      {
        if (pool.fixed(i, j))
          u[i] = inverse[i] = 0;
      }
      const Sparse average = D.transpose() * all.asDiagonal() * D;

      A += Sparse(D * inverse.asDiagonal() * D.transpose()) - pool.subscale * average;
      b -= D * u;
    }
    // At unit weight the projected terms cancel in the interior.
    constexpr Real cancellation =
      1.e-16; // Drop roundoff after cancellation in scaled units.
    A.prune(1., cancellation);
    // Bound the fill of the three-dimensional factor on fine grids.
    constexpr Real fine = 0.125; // Empirical crossover in radii for the graded corridor.
    m_iterative = (pool.solid && pool.h <= fine) || pool.corridor > 0;
    if (m_iterative)
    {
      m_system = std::move(A);
      m_cg.compute(m_system);
      constexpr Real residual = 1.e-10; // Relative residual of pressure impulse.
      m_cg.setTolerance(residual);
    }
    else
    {
      m_solver.compute(A);
      if (m_solver.info() != Eigen::Success || m_solver.vectorD().minCoeff() <= 0)
        Alert::Exception() << "Singular pressure projection." << Alert::Raise;

      if (pool.solid)
        m_system = std::move(A);
    }
    m_pressure = pressure(b);
  }

  Vec Impact::solve(Vec centre, Field& V, Real inverse, bool cavity, Suction suction)
  {
    if (suction != Suction::Off)
    {
      if (cavity)
        Alert::Exception() << "Missing contact surface." << Alert::Raise;
      if (!m_pool.solid)
        m_pool.obstacle = centre;
      WetPatch patch(m_pool, start, step, suction);
      while (true)
      {
        const auto result = project(centre, V, inverse, cavity, &patch);
        if (result)
          return *result;
        if (patch.unilateral())
          break;
      }
    }
    return *project(centre, V, inverse, cavity, nullptr);
  }

  Optional<Vec> Impact::project(
    Vec centre, Field& V, Real inverse, bool cavity, WetPatch* patch)
  {
    auto& pool = m_pool;
    auto& trace = pool.trace;
    const Index opening = patch ? patch->size() : 0;
    const auto residual = [&](Index i, Real impulse, Real r) {
      if (i < opening)
      {
        if (impulse == 0)
          return r;
        if (impulse == patch->lower(i))
          return -r;
        return std::abs(r);
      }
      return impulse > 0 ? std::abs(r) : -r;
    };
    trace.clear();
    pool.held.clear();
    pool.contactArea = 0;
    const auto& mass = pool.mass;
    const Index n = mass.size();
    // Incremental Delassus operator on the active supporting planes.
    // C maps the fluid velocity to normal speeds and C^T applies impulses.
    Vector p = m_pressure, lambda;
    Field response(n, 0), mobility, condensed;
    IndexMap<Index> basis;
    Field u(3, n), impulse(3, n);
    Vec force = Vec::Zero(), U = Vec::Zero();
    if (!cavity && !pool.solid)
      U = V.col(0);
    mismatch = work = 0;
    Field speed, load;
    const bool elastic = pool.solid;
    Field lastLoad;
    std::vector<std::pair<Field, Field>> secants;
    Real seconds = 0;
    Index evaluations = 0, iterations = 0;
    constexpr Index limit = 72; // Refinements of the moved contact geometry.
    for (Index pass = 0;; ++pass)
    {
      const Index old = lambda.size();
      for (Index k = 0; k < 3; ++k)
        impulse.row(k) = (m_div[k].transpose() * p).transpose();
      force.setZero();
      if (elastic)
        load = Field::Zero(3, V.cols());
      for (Index i = 0; i < old; ++i)
      {
        const auto& a = trace[i];
        force -= lambda[i] * a.normal;
        for (Index k = 0; k < 3; ++k)
        {
          impulse.col(a.water[k]) += lambda[i] * a.hat[k] * a.normal;
          if (elastic)
            load.col(a.face[k]) -= lambda[i] * a.weight[k] * a.normal;
        }
      }
      // Opposite x sectors cancel on the body. The fluid still receives
      // the local normal impulse, including its horizontal component.
      if (pool.quadrant)
        force.x() = 0;
      u = m_predictor + impulse * mass.cwiseInverse().asDiagonal();
      for (Index i = 0; i < n; ++i)
      {
        for (Index k = 0; k < 3; ++k)
        {
          if (pool.fixed(i, k))
            u(k, i) = 0;
        }
      }
      if (!pass && opening)
        patch->seed();
      if (elastic)
      {
        const auto begin = std::chrono::steady_clock::now();
        ++evaluations;
        pool.end = material(load);
        seconds +=
          std::chrono::duration<Real>(std::chrono::steady_clock::now() - begin).count();
        // BFGS update of the material mobility in the fixed reference
        // numbering. Changing the contact trace needs no history mapping.
        const Field trial = (pool.end - start) / step;
        if (pass)
        {
          const Field change = load - lastLoad;
          Field measured = trial - speed, model = change;
          for (Index d = 0; d < 3; ++d)
            model.row(d).array() *= diagonal[d].transpose().array() / 2;
          const auto dot = [&](const Field& t) { return change.cwiseProduct(t).sum(); };
          for (const auto& [a, b] : secants)
            model += dot(a) * a - dot(b) * b;
          if (dot(measured) > 0 && dot(model) > 0)
          {
            secants.emplace_back(
              measured / std::sqrt(dot(measured)), model / std::sqrt(dot(model)));
          }
        }
        speed = trial;
        lastLoad = load;
      }
      else if (!cavity && !pool.solid)
      {
        U = V.col(0) + inverse * force;
        U.y() = 0;
        pool.sweep(u, step, centre, U);
      }
      if (trace.size() == old)
      {
        mismatch = 0;
        for (Index i = 0; i < old; ++i)
        {
          const auto& a = trace[i];
          Vec relative = -U;
          for (Index j = 0; j < 3; ++j)
          {
            relative += a.hat[j] * u.col(a.water[j]);
            if (elastic)
              relative -= a.weight[j] * speed.col(a.face[j]);
          }
          const Real r = a.offset / step + a.normal.dot(relative);
          mismatch = std::max(mismatch, residual(i, lambda[i], r));
        }
        if (!elastic)
          break;
        // First converge the material response on the current planes.
        // Generate geometric cuts only from this converged displacement.
        if (mismatch * step <= gapTolerance * pool.h)
        {
          pool.contact(u, step, start, opening);
          if (trace.size() == old)
            break;
        }
      }
      const Index m = trace.size();
      if (pass == limit)
      {
        Alert::Exception() << "Unresolved moving face gap " << pool.penetration
                           << " mismatch " << mismatch << " cuts " << m << Alert::Raise;
      }
      // Pressure response to each touched velocity degree of freedom.
      if (pool.corridor > 0 && !elastic)
      {
        rigidContact(V.col(0), inverse, p, lambda, patch);
        continue;
      }
      // Shared vertices and incremental contact planes reuse these solves.
      const Index prior = basis.size();
      for (Index i = old; i < m; ++i)
      {
        for (Index v : trace[i].water)
        {
          for (Index d = 0; d < 3; ++d)
          {
            if (!pool.fixed(v, d))
              basis.try_emplace(3 * v + d, basis.size());
          }
        }
      }
      const Index size = basis.size();
      std::vector<Math::SparseTriplet<Real>> entries;
      for (const auto& [key, i] : basis)
      {
        const Index v = key / 3, d = key % 3;
        for (Sparse::InnerIterator l(m_div[d], v); l; ++l)
          entries.emplace_back(l.row(), i, l.value() / mass[v]);
      }
      Sparse B(n, size);
      B.setFromTriplets(entries.begin(), entries.end());
      if (size > prior && elastic)
      {
        // Restrict only the derivative to the adjacent pressure nodes.
        // Each trial still solves the full system for its total load.
        IndexMap<Index> image;
        for (const auto& entry : entries)
          image.try_emplace(entry.row(), image.size());
        entries.clear();
        for (auto [i, j] : image)
          entries.emplace_back(i, j, 1);
        Sparse R(n, image.size());
        R.setFromTriplets(entries.begin(), entries.end());
        Eigen::SimplicialLDLT<Sparse> local(R.transpose() * m_system * R);
        if (local.info() != Eigen::Success)
          Alert::Exception() << "Invalid pressure restriction." << Alert::Raise;
        const Sparse D = R.transpose() * B;
        condensed = D.transpose() * local.solve(Field(D));
      }
      else if (size > prior)
      {
        response.conservativeResize(n, size);
        response.rightCols(size - prior) =
          m_solver.solve(Field(B.rightCols(size - prior)));
      }
      Field C = Field::Zero(size, m);
      Vector b(m);
      Field A = Field::Zero(m, m), solid = A;
      for (Index i = 0; i < m; ++i)
      {
        const auto& a = trace[i];
        b[i] = a.offset / step;
        if (elastic)
        {
          for (Index j = 0; j < 3; ++j)
          {
            const Index v = a.face[j];
            b[i] -= a.weight[j] * a.normal.dot(speed.col(v));
            for (Index k = 0; k < m; ++k)
            {
              const auto& t = trace[k];
              for (Index r = 0; r < 3; ++r)
              {
                if (v != t.face[r])
                  continue;
                for (Index d = 0; d < 3; ++d)
                {
                  solid(i, k) += a.weight[j] * t.weight[r] * a.normal[d] * t.normal[d] *
                    diagonal[d][v] / 2;
                }
              }
            }
          }
        }
        else
          b[i] -= a.normal.dot(V.col(0));
        for (Index j = 0; j < 3; ++j)
        {
          const Index v = a.water[j];
          for (Index d = 0; d < 3; ++d)
          {
            if (pool.fixed(v, d))
              continue;
            const Real w = a.hat[j] * a.normal[d];
            b[i] += w * m_predictor(d, v);
            C(basis.at(3 * v + d), i) = w;
            for (Index k = 0; k < m; ++k)
            {
              const auto& t = trace[k];
              for (Index r = 0; r < 3; ++r)
              {
                if (v == t.water[r])
                  A(i, k) += w * t.hat[r] * t.normal[d] / mass[v];
              }
            }
          }
        }
        for (Index k = 0; k < m; ++k)
        {
          for (Index d : {0, 2})
            A(i, k) += inverse * a.normal[d] * trace[k].normal[d];
        }
      }
      if (elastic)
      {
        const Field K = C.transpose() * condensed * C;
        b += C.transpose() * (B.transpose() * p) + K.leftCols(old) * lambda;
        mobility = A - K;
      }
      else
      {
        b += C.transpose() * (B.transpose() * m_pressure);
        mobility = A - C.transpose() * (B.transpose() * response) * C;
      }
      if (elastic)
      {
        const auto project = [&](const Field& a) {
          Vector v = Vector::Zero(m);
          for (Index i = 0; i < m; ++i)
          {
            const auto& t = trace[i];
            for (Index j = 0; j < 3; ++j)
              v[i] += t.weight[j] * t.normal.dot(a.col(t.face[j]));
          }
          return v;
        };
        for (const auto& [a, c] : secants)
        {
          const Vector y = project(a), z = project(c);
          solid += y * y.transpose() - z * z.transpose();
        }
        mobility += solid;
        b -= solid.leftCols(old) * lambda;
      }
      lambda.conservativeResize(m);
      lambda.tail(m - old).setZero();
      for (Index i = 0; i < opening; ++i)
      {
        if (!(mobility(i, i) > 0) || !std::isfinite(b[i]))
        {
          Alert::Exception() << "Invalid opening mobility " << mobility(i, i) << " speed "
                             << b[i] << " normal " << trace[i].normal.transpose()
                             << " water " << trace[i].hat.transpose() << " ball "
                             << trace[i].weight.transpose() << Alert::Raise;
        }
      }

      // Projected coordinate descent tolerates repeated closest features.
      constexpr Index sweeps = 20000; // Cap slow convergence for nearly duplicate cuts.
      const Real tolerance =
        elastic ? gapTolerance / 10 : 1.e-5; // Linearized gap in pitch units.
      for (Index sweep = 0;; ++sweep)
      {
        for (Index i = 0; i < m; ++i)
        {
          const Real r = (b[i] + mobility.col(i).dot(lambda)) / mobility(i, i);
          lambda[i] = i < opening ? std::clamp(lambda[i] - r, patch->lower(i), Real(0))
                                  : std::max(Real(0), lambda[i] - r);
        }
        const Vector gap = b + mobility * lambda;
        mismatch = 0;
        for (Index i = 0; i < m; ++i)
          mismatch = std::max(mismatch, residual(i, lambda[i], gap[i]));
        ++iterations;
        if (mismatch * step <= tolerance * pool.h)
          break;
        if (sweep == sweeps)
          Alert::Exception() << "Face solve residual " << mismatch << Alert::Raise;
      }
      if (elastic)
        p = m_pressure - pressure(B * (C * lambda));
      else
        p = m_pressure - response * (C * lambda);
      if (elastic && m > old)
      {
        // Zero impulse rows are checked again against the actual faces.
        Index keep = 0;
        for (Index i = 0; i < m; ++i)
        {
          if (i >= opening && lambda[i] == 0)
            continue;
          if (keep != i)
          {
            trace[keep] = trace[i];
            lambda[keep] = lambda[i];
          }
          ++keep;
        }
        trace.resize(keep);
        lambda.conservativeResize(keep);
      }
    }
    if (!u.allFinite() || !p.allFinite())
      Alert::Exception() << "Nonfinite impact." << Alert::Raise;
    // Trial loads have no history effects. Only the accepted trial may
    // change the mesh, reaction ledger, wall impulses or energy budget.
    if (patch && patch->release(lambda))
      return {};
    Field gradient(3, n);
    for (Index k = 0; k < 3; ++k)
      gradient.row(k) = rho * (m_div[k] * p).cwiseQuotient(mass).transpose();
    for (Index i = 0; i < n; ++i)
    {
      const Vec arm = Vec::UnitY().cross(pool.x[i]);
      moment += arm.dot(mass[i] * (m_predictor.col(i) - pool.velocity.col(i)));
      for (Index j = 0; j < 3; ++j)
      {
        if (pool.fixed(i, j))
        {
          const Real reaction = -mass[i] * m_predictor(j, i) - impulse(j, i);
          support[j] += reaction;
          moment += arm[j] * reaction;
        }
      }
    }
    pool.couple = 0;
    UnorderedMap<Tri, Real> area;
    for (Index i = 0; i < trace.size(); ++i)
    {
      if (lambda[i] == 0)
        continue;
      const auto& a = trace[i];
      const auto& t = a.water;
      Vec relative = -U;
      for (Index j = 0; j < 3; ++j)
      {
        relative += a.hat[j] * u.col(t[j]);
        if (elastic)
          relative -= a.weight[j] * speed.col(a.face[j]);
      }
      work += lambda[i] * a.normal.dot(relative);
      Vec lever = -centre;
      if (elastic)
        lever.setZero();
      for (Index j = 0; j < 3; ++j)
      {
        lever += a.hat[j] * pool.x[t[j]];
        if (elastic)
          lever -= a.weight[j] * arms.col(a.face[j]);
      }
      pool.couple += lambda[i] * lever.cross(a.normal).y();
      const auto& x = pool.x;
      area[t] = (x[t[1]] - x[t[0]]).cross(x[t[2]] - x[t[0]]).norm() / 2;
      Vec z = Vec::Zero(), actual = -centre;
      if (elastic)
        actual.setZero();
      for (Index j = 0; j < 3; ++j)
      {
        z += a.hat[j] * x[t[j]];
        if (elastic)
          actual -= a.weight[j] * start.col(a.face[j]);
      }
      actual += z;
      const Real ns = lambda[i] * shear * radius * radius * radius / wave;
      const Real speed = a.normal.dot(relative) * wave;
      pool.reactions << pool.interval + 1 << ',' << t[0] << ',' << t[1] << ',' << t[2]
                     << ',' << z.x() * radius << ',' << z.z() * radius << ','
                     << area[t] * radius * radius << ',' << ns << ','
                     << -ns * a.normal.x() << ',' << -ns * a.normal.z() << ','
                     << a.offset * radius << ',' << speed << ',' << ns * speed << ','
                     << actual.norm() * radius << ',' << (z.x() - actual.x()) * radius
                     << ',' << (z.y() - actual.y()) * radius << ','
                     << (z.z() - actual.z()) * radius << ',' << a.normal.x() << ','
                     << a.normal.y() << ',' << a.normal.z() << '\n';
    }
    for (const auto& [t, w] : area)
      pool.contactArea += w;
    if (!cavity && !elastic)
      V.colwise() = U;
    if (!cavity)
    {
      centre.y() = 0;
      pool.obstacle = centre + step * U;
      if (pool.movingRetreat || pool.meridian)
        pool.travel = step * U;
    }
    // Discrete work on the two bodies. The velocity projection is a
    // backward Euler impulse, unlike the midpoint material substeps.
    // Preserve the original fused mass reduction even when the changed
    // contact loop causes the compiler to outline the kinetic energy.
    const Field change = u - m_predictor;
    Real kinetic = 0;
    for (Index i = 0; i < n; ++i)
      kinetic = std::fma(change.col(i).squaredNorm(), mass[i], kinetic);
    kinetic /= 2;
    Real constraint = 0;
    for (Index d = 0; d < 3; ++d)
      constraint += p.dot(m_div[d] * u.row(d).transpose());
    const Real recoil = inverse * (force.x() * force.x() + force.z() * force.z()) / 2;
    const Real net = work + constraint - kinetic - recoil;
    constexpr Real joule = shear * radius * radius * radius;
    if (pool.audit)
    {
      Field fluid(3, n);
      for (Index d = 0; d < 3; ++d)
        fluid.row(d) = (m_div[d].transpose() * p).transpose();
      pool.audit->project(pool, step, m_predictor, fluid, impulse, u);
    }
    pool.velocity = u;
    pool.move(step, p, gradient, std::max(Real(0), net));
    std::ofstream budget("projection.csv", std::ios::app);
    if (pool.interval == 1)
      budget << "step,contact,pressure,projection,recoil,net,afterTransfer\n";
    budget << std::setprecision(16) << pool.interval << ',' << work * joule << ','
           << constraint * joule << ',' << -kinetic * joule << ',' << -recoil * joule
           << ',' << net * joule << ',' << (net + pool.transfer) * joule << '\n';
    std::ofstream timing("iterations.csv", std::ios::app);
    timing << pool.interval << ',' << trace.size() << ',' << iterations << ','
           << evaluations << ',' << seconds << '\n';
    if (reactions)
      *reactions = std::move(lambda);
    return force;
  }
}
