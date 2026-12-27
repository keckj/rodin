/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "Impact.h"

namespace FreeSurface
{
  Impact::Impact(Basin& pool, Real dt, bool ambient)
    : step(dt),
      m_pool(pool)
  {
    using Entries = std::vector<Math::SparseTriplet<Real>>;
    const Index n = pool.x.size(), m = pool.trace.size();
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
    // Integrate the normal boundary flux by the vertex rule on wet
    // material faces. This pairs hydrostatic traction with precisely
    // the same area normals as the slip constraints.
    for (const Tri& t : pool.contact)
    {
      const Vec a = (x[t[2]] - x[t[0]]).cross(x[t[1]] - x[t[0]]) / 2;
      for (Index i : t)
      {
        for (Index j : t)
        {
          for (Index k = 0; k < 3; ++k)
            divergence[k].emplace_back(i, j, a[k] * (i == j ? 2 : -1) / 12);
        }
      }
    }
    Sparse L(n, n);
    L.setFromTriplets(laplace.begin(), laplace.end());
    // Semi-implicit surface energy. Remove boundary conormals so a flat,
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
        load.col(f[j]) -= tension * dt * a * G.col(j);
        std::array<Index, 2> edge{std::min(i, k), std::max(i, k)};
        if (!boundary.erase(edge))
          boundary.emplace(edge, -tension * dt * a * G.col(j));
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
    Sparse K = dt * viscosity * L + (dt * dt * tension) * T;
    Vector diagonal = mass;
    for (Index i = 0; i < n; ++i)
    {
      if (!mass[i])
        diagonal[i] = 1;
    }
    Sparse predictor = K;
    predictor += Sparse(diagonal.asDiagonal());
    Eigen::SimplicialLDLT<Sparse> diffuse(predictor);
    if (diffuse.info() != Eigen::Success)
      Alert::Exception() << "Singular predictor." << Alert::Raise;
    const Field rhs = pool.velocity * mass.asDiagonal() + load;
    m_predictor = diffuse.solve(rhs.transpose()).transpose();
    diffusion = (m_predictor * K).cwiseProduct(m_predictor).sum();
    capillary = m_predictor.cwiseProduct(load).sum();
    support = load.rowwise().sum();
    transient = pool.kinetic(m_predictor - pool.velocity);
    weight = 0;
    for (Index i = 0; i < n; ++i)
    {
      if (mass[i])
        m_predictor(2, i) -= gravity * dt;
    }
    // A pressure impulse equal to the hydrostatic head has no stabilization
    // residual. The coefficient is the transient limit of Q3a's tau/dt.
    constexpr Real tau = 0.25;
    m_stabilization = (tau / rho) * L;
    m_hydro.resize(n);
    for (Index i = 0; i < n; ++i)
      m_hydro[i] = -rho * gravity * dt * x[i].z();
    Sparse A = m_stabilization;
    Vector b = m_stabilization * m_hydro;
    Vector interior = Vector::Ones(n);
    if (ambient)
    {
      // Restrict both the pressure and its test space. The surface
      // tension load is already included in the velocity predictor.
      for (const Tri& t : pool.surface)
      {
        for (Index i : t)
          interior[i] = 0;
      }
      A = interior.asDiagonal() * m_stabilization * interior.asDiagonal();
      b.array() *= interior.array();
    }
    Vector inactive(n);
    for (Index i = 0; i < n; ++i)
      inactive[i] = mass[i] ? 1 - interior[i] : 1;
    A += Sparse(inactive.asDiagonal());
    for (Index j = 0; j < 3; ++j)
    {
      auto& D = m_div[j];
      D.resize(n, n);
      D.setFromTriplets(divergence[j].begin(), divergence[j].end());
      if (ambient)
        D = Sparse(interior.asDiagonal() * D);
      Vector inverse = Vector::Zero(n), u = m_predictor.row(j).transpose();
      for (Index i = 0; i < n; ++i)
      {
        if (x[i][j] == pool.low[j] || x[i][j] == pool.high[j])
          u[i] = 0;
        else if (mass[i])
          inverse[i] = 1 / mass[i];
      }
      A += Sparse(D * inverse.asDiagonal() * D.transpose());
      b -= D * u;
    }
    m_solver.compute(A);
    if (m_solver.info() != Eigen::Success || m_solver.vectorD().minCoeff() <= 0)
      Alert::Exception() << "Singular pressure projection." << Alert::Raise;
    m_pressure = m_solver.solve(b);
    Entries trace;
    m_free.resize(m);
    mobility = Field::Zero(m, m);
    for (Index k = 0; k < m; ++k)
    {
      const auto& l = pool.trace[k];
      const Index i = l.node;
      m_free[k] = l.normal.dot(m_predictor.col(i));
      mobility(k, k) = 1 / mass[i];
      for (Index j = 0; j < 3; ++j)
      {
        for (Sparse::InnerIterator d(m_div[j], i); d; ++d)
          trace.emplace_back(d.row(), k, d.value() * l.normal[j] / mass[i]);
      }
    }
    // Normal response after eliminating pressure, H = C M^-1 C^T -
    // B^T A^-1 B with B = D M^-1 C^T and A = D M^-1 D^T + S.
    m_trace.resize(n, m);
    m_trace.setFromTriplets(trace.begin(), trace.end());
    if (m)
    {
      m_free += m_trace.transpose() * m_pressure;
      const Field rhsTrace(m_trace);
      Field response(n, m);
#ifdef _OPENMP
#pragma omp parallel for
#endif
      for (Index k = 0; k < m; ++k)
        response.col(k) = m_solver.solve(rhsTrace.col(k));
      mobility -= m_trace.transpose() * response;
    }
  }

  Vector Impact::residual(const Field& U, const Vector& lambda) const
  {
    Vector r = m_free - mobility * lambda;
    for (Index i = 0; i < m_pool.trace.size(); ++i)
    {
      const auto& l = m_pool.trace[i];
      r[i] -= l.normal.dot(l(U));
    }
    return r;
  }

  Field Impact::combined(const std::array<Vector, 3>& inverse) const
  {
    Field A = mobility;
    for (Index i = 0; i < m_pool.trace.size(); ++i)
    {
      const auto& a = m_pool.trace[i];
      for (Index j = 0; j < m_pool.trace.size(); ++j)
      {
        const auto& b = m_pool.trace[j];
        const auto pair = [&](Index v, Real weight) {
          const Real w = (v == b.i ? 1 - b.r : 0) + (v == b.j ? b.r : 0);
          for (Index k = 0; k < 3; ++k)
            A(i, j) += weight * w * a.normal[k] * b.normal[k] * inverse[k][v] / 2;
        };
        pair(a.i, 1 - a.r);
        pair(a.j, a.r);
      }
    }
    return A;
  }

  Vector Impact::compress(const Field& A, const Vector& b)
  {
    // Normals point out of the ball. Minimize x.A.x/2 - b.x for x <= 0.
    // On a separating node x = 0 and the gap speed b - A.x is nonnegative.
    auto open = (b.array() >= 0).eval();
    constexpr Index limit = 64;
    constexpr Real roundoff = 1.e-12; // Speed in shear-wave units.
    for (Index pass = 0; pass < limit; ++pass)
    {
      Field B = A;
      Vector rhs = b;
      for (Index i = 0; i < b.size(); ++i)
      {
        if (!open[i])
          continue;
        B.row(i).setZero();
        B.col(i).setZero();
        B(i, i) = 1;
        rhs[i] = 0;
      }
      const Vector x = B.ldlt().solve(rhs);
      const Vector gap = b - A * x;
      if (!gap.allFinite())
        Alert::Exception() << "Nonfinite normal response." << Alert::Raise;
      bool done = true;
      for (Index i = 0; i < b.size(); ++i)
      {
        const bool separate = open[i] ? gap[i] >= -roundoff : x[i] > 0;
        done &= separate == open[i];
        open[i] = separate;
      }
      if (done)
        return x;
    }
    Alert::Exception() << "Normal contact set did not converge." << Alert::Raise;
    return {};
  }

  Field Impact::force(const Vector& lambda, Index n) const
  {
    Field f = Field::Zero(3, n);
    for (Index k = 0; k < m_pool.trace.size(); ++k)
    {
      const auto& l = m_pool.trace[k];
      f.col(l.i) += (1 - l.r) * lambda[k] * l.normal;
      f.col(l.j) += l.r * lambda[k] * l.normal;
    }
    return f;
  }

  void Impact::apply(const Vector& lambda, const Field& U)
  {
    const auto& mass = m_pool.mass;
    auto& u = m_pool.velocity;
    const Vector p = m_pressure + m_solver.solve(Vector(m_trace * lambda));
    if (!lambda.allFinite() || !p.allFinite())
      Alert::Exception() << "Nonfinite pressure or impulse." << Alert::Raise;
    pressure = p.dot(m_stabilization * (p - m_hydro));
    Field impulse(3, mass.size());
    for (Index k = 0; k < 3; ++k)
      impulse.row(k) = (m_div[k].transpose() * p).transpose();
    for (Index k = 0; k < m_pool.trace.size(); ++k)
    {
      const auto& l = m_pool.trace[k];
      impulse.col(l.node) -= l.normal * lambda[k];
    }

    for (Index i = 0; i < mass.size(); ++i)
    {
      if (!mass[i])
        continue;
      for (Index j = 0; j < 3; ++j)
      {
        u(j, i) = m_predictor(j, i) + impulse(j, i) / mass[i];
        if (m_pool.x[i][j] == m_pool.low[j] || m_pool.x[i][j] == m_pool.high[j])
        {
          support[j] -= mass[i] * u(j, i);
          u(j, i) = 0;
        }
      }
    }
    weight = -step * gravity * u.row(2).dot(mass);
    for (Index i = 0; i < mass.size(); ++i)
    {
      if (mass[i])
        m_predictor(2, i) += gravity * step;
    }
    transient += m_pool.kinetic(u - m_predictor);
    mismatch = work = 0;
    for (Index k = 0; k < m_pool.trace.size(); ++k)
    {
      const auto& l = m_pool.trace[k];
      const Real r = l.normal.dot(l(U) - u.col(l.node));
      mismatch = std::max(mismatch, violation(-r, lambda[k]));
      work += lambda[k] * r;
    }
  }
}
