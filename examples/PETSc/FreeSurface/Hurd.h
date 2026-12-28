/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_HURD_H
#define RODIN_FREESURFACE_HURD_H

#include "Entry.h"

namespace FreeSurface
{
  /**
   * @brief Transient network for the middle silicone of Hurd et al., Appendix A.
   *
   * ## Architecture
   *
   * Carry Q = inverse(Cp) at each material integration point. With m = 1 the
   * equivalent stress cancels in A20. Pulling that equation back gives
   * Q' = -3 rate GT/tau0 (sqrt(tr Cp) - sqrt(3) + xi)^n
   *       (Q C Q - tr(C Q) Q/3).
   * Use isochoric C to keep the macroelement volume penalty separate.
   * Each trial starts from the committed field. An explicit midpoint step
   * for Q uses the same midpoint deformation as the momentum equation.
   */
  class Hurd
  {
    public:
      /// Table 1, SI units, radius 48.7 mm.
      static constexpr Real R = 0.0487, G = 6900, massDensity = 1070;
      static constexpr Real rate = 0.0041, exponent = -0.488;
      static constexpr Real offset = 0.0866, referenceStress = 1;

      /// Allocate identity metrics at @p count volume points.
      explicit Hurd(Index count)
        : m_metric(count, Tensor::Identity()),
          m_trial(count)
      {}

      /// @returns Dynamic nominal stress in units of G at point @p i from old and midpoint gradients @p F and @p A over @p seconds.
      Tensor stress(Index i, const Tensor& F, const Tensor& A, Real seconds)
      {
        const auto flow = [](const Tensor& X, const Tensor& Q) -> Tensor {
          const Tensor C = X.transpose() * X / std::pow(X.determinant(), Real(2) / 3);
          const Real stretch = std::sqrt(Q.inverse().trace()) - std::sqrt(Real(3));
          return (-3 * rate * G / referenceStress *
                   std::pow(stretch + offset, exponent)) *
            (Q * C * Q - (C * Q).trace() / 3 * Q);
        };
        const auto normalize = [](const Tensor& Q) -> Tensor {
          const Tensor S = (Q + Q.transpose()) / 2;
          const Real det = S.determinant();
          if (!(S(0, 0) > 0 && S.topLeftCorner<2, 2>().determinant() > 0 && det > 0))
            Alert::Exception() << "Invalid transient metric." << Alert::Raise;
          return S / std::cbrt(det);
        };
        const Tensor& old = m_metric.at(i);
        const Tensor Q = normalize(old + (seconds / 2) * flow(F, old));
        m_trial[i] = normalize(old + seconds * flow(A, Q));
        const Tensor B = A * Q * A.transpose();
        return (A * Q - (B.trace() / 3) * A.inverse().transpose()) /
          std::pow(A.determinant(), Real(2) / 3);
      }

      /// Advance history after acceptance of the material step.
      void commit()
      {
        m_metric.swap(m_trial);
      }

      /// @returns The committed inverse plastic metric at @p i.
      const Tensor& metric(Index i) const
      {
        return m_metric.at(i);
      }

    private:
      std::vector<Tensor> m_metric, m_trial;
  };
}

#endif
