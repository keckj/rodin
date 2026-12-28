/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "Impact.h"

namespace FreeSurface
{
  /**
   * Solve the rigid projection on long strips without storing the dense
   * response of the entire tank to every touched degree of freedom.
   * Keep the pressure increment as a variable. Its diagonal block is the
   * usual stabilized pressure matrix. For fixed pressure, coordinate descent
   * on the contact rows only couples nearby cuts and the two translations.
   * Accelerate by CG on the current positive set. Always recheck contact
   * with a fresh global pressure solve before accepting the result.
   */
  void Impact::rigidContact(const Vec& velocity, Real inverse, Vector& p, Vector& lambda)
  {
    const auto& cuts = m_pool.trace;
    const Index n = m_pool.x.size(), m = cuts.size(), old = lambda.size();
    lambda.conservativeResize(m);
    lambda.tail(m - old).setZero();
    std::vector<Math::SparseTriplet<Real>> coupling, stencil;
    Vector offset(m);
    Field axes(2, m);
    for (Index i = 0; i < m; ++i)
    {
      const auto& a = cuts[i];
      axes(0, i) = a.normal.x();
      axes(1, i) = a.normal.z();
      offset[i] = a.offset / step - a.normal.dot(velocity);
      for (Index j = 0; j < 3; ++j)
      {
        const Index v = a.water[j];
        for (Index d = 0; d < 3; ++d)
        {
          if (m_pool.fixed(v, d))
            continue;
          const Real w = a.hat[j] * a.normal[d];
          offset[i] += w * m_predictor(d, v);
          stencil.emplace_back(3 * v + d, i, w / std::sqrt(m_pool.mass[v]));
          for (Sparse::InnerIterator f(m_div[d], v); f; ++f)
            coupling.emplace_back(f.row(), i, w * f.value() / m_pool.mass[v]);
        }
      }
    }
    Sparse B(n, m), C(3 * n, m);
    B.setFromTriplets(coupling.begin(), coupling.end());
    C.setFromTriplets(stencil.begin(), stencil.end());
    const Sparse H = C.transpose() * C;
    const Vector diag = H.diagonal() + inverse * axes.colwise().squaredNorm().transpose();
    const Vector scale = m_system.diagonal().cwiseInverse();
    const auto apply = [&](const Vector& v) -> Vector {
      return H * v + inverse * axes.transpose() * (axes * v);
    };
    const auto error = [&](const Vector& r) -> Real {
      Real e = 0;
      for (Index i = 0; i < m; ++i)
        e = std::max(e, lambda[i] > 0 ? std::abs(r[i]) : -r[i]);
      return e;
    };
    // Same physical acceptance criterion as the dense rigid solve.
    const Real tolerance = 1.e-5 * m_pool.h / step;
    constexpr Index maxSweeps = 20000, batch = 8, krylov = 48;
    Vector delta = p - m_pressure;
    const Vector base = offset + B.transpose() * m_pressure;
    for (Index sweep = 0; sweep < maxSweeps; sweep += batch)
    {
      Vector gap = base + B.transpose() * delta + apply(lambda);
      for (Index j = 0; j < batch; ++j)
      {
        Vec shift = Vec::Zero();
        for (Index i = 0; i < m; ++i)
        {
          const Real r = gap[i] + shift.x() * axes(0, i) + shift.z() * axes(1, i);
          const Real next = std::max(Real(0), lambda[i] - r / diag[i]);
          const Real diff = next - lambda[i];
          if (diff == 0)
            continue;
          lambda[i] = next;
          for (Sparse::InnerIterator f(H, i); f; ++f)
            gap[f.row()] += f.value() * diff;
          shift.x() += inverse * diff * axes(0, i);
          shift.z() += inverse * diff * axes(1, i);
        }
        gap += axes.row(0).transpose() * shift.x() + axes.row(1).transpose() * shift.z();
        if (error(gap) <= tolerance)
          break;
      }
      Vector rp = -m_system * delta - B * lambda;
      const Vector active = (lambda.array() > 0).select(diag.cwiseInverse().array(), 0);
      // The pressure residual has units of volume rate. Divide its
      // preconditioned energy norm by the smallest contact mass scale.
      const Real bound = tolerance * tolerance / diag.maxCoeff();
      if (rp.dot(scale.cwiseProduct(rp)) <= bound && error(gap) <= tolerance)
      {
        delta = -pressure(B * lambda);
        p = m_pressure + delta;
        if (error(offset + B.transpose() * p + apply(lambda)) <= tolerance)
          return;
        continue;
      }
      Vector rc = -gap, dp = scale.cwiseProduct(rp), dc = active.cwiseProduct(rc);
      Real norm = rp.dot(dp) + rc.dot(dc);
      // Truncated joint correction. Reject a singular or non-descent
      // direction, and reproject all negative rows before the next sweep.
      for (Index j = 0; j < krylov && norm > bound / 4; ++j)
      {
        const Vector ap = m_system * dp + B * dc;
        const Vector ac = B.transpose() * dp + apply(dc);
        const Real curvature = dp.dot(ap) + dc.dot(ac);
        if (!(curvature > 0))
          break;
        const Real alpha = norm / curvature;
        delta += alpha * dp;
        lambda += alpha * dc;
        rp -= alpha * ap;
        rc -= alpha * ac;
        const Vector zp = scale.cwiseProduct(rp), zc = active.cwiseProduct(rc);
        const Real next = rp.dot(zp) + rc.dot(zc);
        dp = zp + (next / norm) * dp;
        dc = zc + (next / norm) * dc;
        norm = next;
      }
      lambda = lambda.cwiseMax(0);
      if (!delta.allFinite() || !lambda.allFinite())
        Alert::Exception() << "Nonfinite rigid contact iterate." << Alert::Raise;
    }
    Alert::Exception() << "Unresolved rigid contact block." << Alert::Raise;
  }
}
