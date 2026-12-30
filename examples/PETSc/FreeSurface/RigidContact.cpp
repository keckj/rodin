/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "Impact.h"
#include "WetPatch.h"

namespace FreeSurface
{
  /**
   * Solve the rigid projection on long strips without storing the dense
   * response of the entire tank to every touched degree of freedom.
   * Restrict only the derivative to the adjacent pressure nodes, as in
   * the elastic solve. Resolve all multipliers by coordinate descent.
   * Use a fresh full pressure solution for the actual gap residual.
   */
  void Impact::rigidContact(
    const Vec& velocity, Real inverse, Vector& p, Vector& lambda, const WetPatch* patch)
  {
    const Index opening = patch ? patch->size() : 0;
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
      axes(0, i) = m_pool.quadrant ? 0 : a.normal.x();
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
    // Include the complete pressure support of each contact row.
    IndexMap<Index> image;
    for (const auto& entry : coupling)
      image.try_emplace(entry.row(), image.size());
    // Include a further ring of the pressure stencil. It reduces the
    // iteration count on thin surface layers without truncating the
    // pressure solution used for the contact residual.
    IndexVector support;
    for (const auto& [i, j] : image)
      support.push_back(i);
    for (Index i : support)
    {
      for (Sparse::InnerIterator f(m_system, i); f; ++f)
        image.try_emplace(f.row(), image.size());
    }
    std::vector<Math::SparseTriplet<Real>> entries;
    for (const auto& [i, j] : image)
      entries.emplace_back(i, j, 1);
    Sparse R(n, image.size());
    R.setFromTriplets(entries.begin(), entries.end());
    Eigen::SimplicialLDLT<Sparse> local(R.transpose() * m_system * R);
    if (local.info() != Eigen::Success)
      Alert::Exception() << "Invalid rigid pressure restriction." << Alert::Raise;
    const Sparse D = R.transpose() * B;
    const Field K = D.transpose() * local.solve(Field(D));
    const Field A = Field(H) + inverse * axes.transpose() * axes;
    const Field mobility = A - K;
    const auto error = [&](const Vector& r) -> Real {
      Real e = 0;
      for (Index i = 0; i < m; ++i)
      {
        const Real lower = i < opening ? patch->lower(i) : 0;
        if (i < opening && lambda[i] == 0)
          e = std::max(e, r[i]);
        else
          e = std::max(e, lambda[i] > lower ? std::abs(r[i]) : -r[i]);
      }
      return e;
    };
    // Same physical acceptance criterion as the dense rigid solve.
    const Real tolerance = 1.e-5 * m_pool.h / step;
    constexpr Index maxSweeps = 20000, maxCorrections = 72;
    for (Index correction = 0; correction < maxCorrections; ++correction)
    {
      const Vector b = offset + B.transpose() * p + K * lambda;
      for (Index sweep = 0; sweep < maxSweeps; ++sweep)
      {
        for (Index i = 0; i < m; ++i)
        {
          const Real r = (b[i] + mobility.col(i).dot(lambda)) / mobility(i, i);
          lambda[i] = i < opening ? std::clamp(lambda[i] - r, patch->lower(i), Real(0))
                                  : std::max(Real(0), lambda[i] - r);
        }
        // Leave half the allowed residual for nonlocal pressure feedback.
        if (error(b + mobility * lambda) <= tolerance / 2)
          break;
      }
      const Vector guess = m_pressure - p;
      p = m_pressure - m_cg.solveWithGuess(B * lambda, guess);
      if (m_cg.info() != Eigen::Success)
        Alert::Exception() << "Contact pressure iteration failed." << Alert::Raise;
      const Real gap = error(offset + B.transpose() * p + A * lambda);
      if (!lambda.allFinite() || !p.allFinite())
        Alert::Exception() << "Nonfinite rigid contact iterate." << Alert::Raise;
      if (gap <= tolerance)
        return;
      if (correction + 1 == maxCorrections)
      {
        Alert::Exception() << "Rigid gap " << gap << " limit " << tolerance
                           << Alert::Raise;
      }
    }
  }
}
