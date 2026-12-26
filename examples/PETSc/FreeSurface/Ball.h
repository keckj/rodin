/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#ifndef RODIN_FREESURFACE_BALL_H
#define RODIN_FREESURFACE_BALL_H

#include "Entry.h"
#include <chrono>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <Eigen/SparseCholesky>
#include <Rodin/QF/WitherdenVincent.h>
#include "Flow.h"

namespace FreeSurface
{
  using namespace Geometry;
  using namespace Variational;

  /// @returns Cofactors of @p A without division by its determinant.
  inline Tensor cof(const Tensor& A)
  {
    Tensor C;
    for (Index i = 0; i < 3; ++i)
      C.col(i) = A.col((i + 1) % 3).cross(A.col((i + 2) % 3));
    return C;
  }

  /// @returns Discrete determinant gradient between @p F and @p H.
  inline Tensor volumeGradient(const Tensor& F, const Tensor& H)
  {
    // Simpson's rule in C = F^T F. Its symmetric gradient preserves angular momentum.
    const Tensor A = F.transpose() * F, B = H.transpose() * H;
    return (F + H) * (cof((A + B) / 2) + cof(B - A) / 12) /
      (F.determinant() + H.determinant());
  }

  /**
   * @brief Mixed P1 displacement with one constant pressure per macroelement.
   *
   * ## Architecture
   *
   * Assemble the lumped mass, reference gradients and normal contact trace once.
   * In each midpoint iteration project the unconstrained momentum update onto
   * the kernel of the discrete volume derivative in the mass metric.
   */
  class Ball
  {
    struct Cell
    {
      std::array<Index, 4> nodes, entries;
      Math::FixedSizeMatrix<Real, 3, 4> gradient;
      Index group;
      Real volume;

      /// @returns Material gradient of the nodal field @p x.
      Tensor deformation(const Field& x) const
      {
        Tensor F;
        for (Index i = 1; i < 4; ++i)
          F.col(i - 1) = x.col(nodes[i]) - x.col(nodes[0]);
        return F * gradient.rightCols<3>().transpose();
      }
    };

    struct Sample
    {
      std::array<Index, 3> nodes;
      Vec shape;
      Real area;

      /// @returns Height interpolated from @p x above the rigid plane.
      Real height(const Field& x) const
      {
        Real y = 1;
        for (Index i = 0; i < 3; ++i)
          y += shape[i] * x(2, nodes[i]);
        return y;
      }
    };

    public:
      /**
       * @param mesh Unit ball with one tag per macroelement.
       * @param half Impose y symmetry on the equatorial cut.
       * @param wall Wall stiffness in units of G/R.
       * @param bulk Additional stiffness on the unresolved volume change, in G.
       * @param viscosity Kelvin-Voigt viscosity in Pa s.
       * @param order Quadrature degree for the wall potential.
       */
      Ball(MMG::Mesh& mesh, bool half, Real wall, Real bulk, Real viscosity, size_t order)
        : m_wall(wall),
          m_bulk(bulk),
          m_viscosity(viscosity * wave / (radius * shear)),
          m_analyzed(false)
      {
        if (!(wall >= 0 && bulk >= 0 && viscosity >= 0))
        {
          Alert::Exception() << "Expected nonnegative stiffnesses and viscosity."
                             << Alert::Raise;
        }
        mesh.getConnectivity().compute(2, 3);
        P1 V(mesh);
        TrialFunction u(V);
        TestFunction v(V);
        BilinearForm mass(u, v);
        mass = Integral(u, v);
        mass.assemble();
        const Index n = V.getSize();
        m_mass = mass.getOperator() * Vector::Ones(n);
        m_X.resize(3, n);
        for (auto& D : m_inverse)
          D = m_mass.cwiseInverse();
        for (Index j = 0; j < mesh.getVertexCount(); ++j)
        {
          const Index i = V.getDOFs(0, j)[0];
          const auto x = mesh.getVertexCoordinates(j);
          for (Index k = 0; k < 3; ++k)
            m_X(k, i) = x[k];
          if (half && x[1] == 0)
            m_inverse[1][i] = 0;
        }
        auto gradient = Grad(u);
        Index groups = 0;
        std::vector<Math::SparseTriplet<Real>> support;
        for (auto c = mesh.getCell(); c; ++c)
        {
          const auto tag = c->getAttribute();
          if (!tag || *tag <= 0 || c->getGeometry() != Polytope::Type::Tetrahedron)
            Alert::Exception() << "Expected labelled tetrahedra." << Alert::Raise;
          auto& K = m_cells.emplace_back();
          K.group = *tag - 1;
          groups = std::max(groups, K.group + 1);
          K.volume = c->getMeasure();
          const Point x(*c, Polytope::Traits(c->getGeometry()).getCentroid());
          if (!(x.getJacobian().determinant() > 0))
            Alert::Exception() << "Invalid reference orientation." << Alert::Raise;
          gradient.setPolytope(*c).setIntegrationPoint(x);
          const auto& ids = V.getDOFs(3, c->getIndex());
          for (Index i = 0; i < 4; ++i)
          {
            K.nodes[i] = ids[i];
            support.emplace_back(ids[i], K.group, 1);
            for (Index j = 0; j < 3; ++j)
              K.gradient(j, i) = gradient.getBasis(i)[j];
          }
        }
        Sparse pattern(n, groups);
        pattern.setFromTriplets(support.begin(), support.end());
        for (auto& B : m_B)
          B = pattern;
        m_volume = Vector::Zero(groups);
        for (auto& K : m_cells)
        {
          m_volume[K.group] += K.volume;
          for (Index i = 0; i < 4; ++i)
            K.entries[i] = &pattern.coeffRef(K.nodes[i], K.group) - pattern.valuePtr();
        }
        if (!groups || m_volume.minCoeff() <= 0)
        {
          Alert::Exception() << "Expected contiguous pressure labels from one."
                             << Alert::Raise;
        }
        if (!QF::WitherdenVincent::isAvailable(order, Polytope::Type::Triangle))
          Alert::Exception() << "Unavailable contact rule." << Alert::Raise;
        std::ofstream faces("skin.dat");
        for (auto f = mesh.getBoundary(); f; ++f)
        {
          const auto& ids = V.getDOFs(2, f->getIndex());
          if (half && m_X(1, ids[0]) == 0 && m_X(1, ids[1]) == 0 && m_X(1, ids[2]) == 0)
            continue;
          m_faces.push_back({ids[0], ids[1], ids[2]});
          faces << ids[0] << ' ' << ids[1] << ' ' << ids[2] << '\n';
          const auto& q =
            QF::QuadratureFormula::get<QF::WitherdenVincent>(order, f->getGeometry());
          const auto& points = f->getQuadrature(q);
          const auto& fe = V.getFiniteElement(2, f->getIndex());
          for (Index j = 0; j < points.getSize(); ++j)
          {
            auto& s = m_skin.emplace_back();
            s.area = q.getWeight(j) * points.getPoint(j).getDistortion();
            for (Index i = 0; i < 3; ++i)
            {
              s.nodes[i] = ids[i];
              s.shape[i] = fe.getBasis(i)(q.getPoint(j));
            }
          }
        }
      }

      /// Run @p name on @p mesh for @p steps intervals of @p dt seconds with excitation @p speed and output stride @p stride.
      void run(const MMG::Mesh& mesh, StringView name, Real dt, size_t steps, Real speed,
        size_t stride);

      friend class Entry;

    private:
      /// @returns Viscous nominal stress for midpoint gradient @p A and material velocity gradient @p D.
      Tensor viscous(const Tensor& A, const Tensor& D) const
      {
        const Real J = A.determinant();
        if (!(J > 0))
          Alert::Exception() << "Invalid current configuration." << Alert::Raise;
        const Tensor C = cof(A);
        const Tensor L = D * C.transpose() / J;
        return m_viscosity * (L + L.transpose()) * C;
      }

      /// @returns Updated stage velocity, empty for an inverted iterate, for old position @p X, predictor @p Y, midpoint velocity @p W, velocity @p V and dimensionless step @p h.
      Field stage(const Field& X, const Field& Y, const Field& W, const Field& V, Real h)
      {
        Field r = Field::Zero(3, X.cols());
        for (auto& B : m_B)
          std::fill_n(B.valuePtr(), B.nonZeros(), 0.);
        for (const auto& K : m_cells)
        {
          const Tensor F = K.deformation(X), H = K.deformation(Y);
          const Real J = F.determinant(), L = H.determinant();
          if (!(L > 0))
            return {};
          const Real secant = J == L ? 1 / J : std::log1p((L - J) / J) / (L - J);
          const Tensor C = volumeGradient(F, H);
          Tensor P = (F + H) / 2 + (m_bulk * (J + L - 1 - 1 / (J * L)) / 4 - secant) * C;
          if (m_viscosity > 0)
            P += viscous((F + H) / 2, K.deformation(W));
          for (Index i = 0; i < 4; ++i)
          {
            const Vec g = K.volume * K.gradient.col(i);
            r.col(K.nodes[i]) += P * g;
            const Vec b = C * g;
            for (Index j = 0; j < 3; ++j)
              m_B[j].valuePtr()[K.entries[i]] += b[j];
          }
        }
        if (m_wall > 0)
        {
          for (const auto& s : m_skin)
          {
            const Real a = s.height(X), b = s.height(Y);
            if (a >= 0 && b >= 0)
              continue;
            const Real slope = a * b >= 0 ? a + b : (b < 0 ? b * b : -a * a) / (b - a);
            for (Index i = 0; i < 3; ++i)
              r(2, s.nodes[i]) += s.area * m_wall * slope * s.shape[i] / 2;
          }
        }
        // B stores the transpose of the constraint, one block per component.
        Field U = V;
        Sparse S(m_volume.size(), m_volume.size());
        Vector rhs = Vector::Zero(m_volume.size());
        for (Index j = 0; j < 3; ++j)
        {
          U.row(j) -=
            (h / 2) * (m_inverse[j].asDiagonal() * r.row(j).transpose()).transpose();
          const auto& B = m_B[j];
          S += Sparse(B.transpose() * (m_inverse[j].asDiagonal() * B));
          rhs += B.transpose() * U.row(j).transpose();
        }
        if (!m_analyzed)
        {
          m_solver.analyzePattern(S);
          m_analyzed = true;
        }
        m_solver.factorize(S);
        if (m_solver.info() != Eigen::Success || m_solver.vectorD().minCoeff() <= 0)
          Alert::Exception() << "Singular pressure Schur complement." << Alert::Raise;
        const Vector impulse = m_solver.solve(rhs);
        for (Index j = 0; j < 3; ++j)
          U.row(j) -= (m_inverse[j].asDiagonal() * (m_B[j] * impulse)).transpose();
        return U;
      }

      /// @returns Success of one midpoint step from @p X and @p V under acceleration @p load for @p h. Accumulate @p dissipated and report @p iterations, @p change and stage @p U. The driven @p spin uses @p omega.
      bool advance(Field& X, Field& V, Field& load, Real h, Real& dissipated,
        size_t& iterations, Real& change, Field& U, bool spin = false, Real omega = 0)
      {
        // A short Anderson history limits storage at the largest grid.
        constexpr size_t depth = 6;
        Field lastResidual = V, lastUpdate = V;
        Field residuals(V.size(), depth), updates(V.size(), depth);
        // Absolute floor in wave-speed units, with the disk's relative scaling.
        constexpr Real relative = 1.e-10;
        constexpr size_t limit = 50; // Stop noncontractive midpoint iterations.

        U = V;
        iterations = 0;
        while (iterations < limit)
        {
          const Field Y = X + h * U;
          if (spin)
          {
            for (Index j : {0, 2})
              load.row(j) = -omega * omega * (X.row(j) + Y.row(j)) / 2;
          }
          const Field updated = stage(X, Y, U, V + h / 2 * load, h);
          if (!updated.size())
            return false;
          const Field residual = updated - U;
          change = residual.cwiseAbs().maxCoeff();
          ++iterations;
          if (change <= relative * std::max(Real(1), updated.cwiseAbs().maxCoeff()))
          {
            U = updated;
            if (m_viscosity > 0)
            {
              const Field midpoint = X + h / 2 * U;
              for (const auto& K : m_cells)
              {
                const Tensor D = K.deformation(U);
                dissipated += h * K.volume *
                  viscous(K.deformation(midpoint), D).cwiseProduct(D).sum();
              }
            }
            X += h * U;
            V = 2 * U - V;
            return true;
          }
          U = updated;
          if (iterations > 1)
          {
            // Minimize the mixed residual over recent differences.
            const Index slot = (iterations - 2) % depth;
            residuals.col(slot) = residual.reshaped() - lastResidual.reshaped();
            updates.col(slot) = updated.reshaped() - lastUpdate.reshaped();
            const Index count = std::min(depth, iterations - 1);
            const Vector weights =
              residuals.leftCols(count).colPivHouseholderQr().solve(residual.reshaped());
            U.reshaped() -= updates.leftCols(count) * weights;
          }
          lastResidual = residual;
          lastUpdate = updated;
        }
        return false;
      }

      Real m_wall, m_bulk, m_viscosity;
      Field m_X;
      Vector m_mass, m_volume;
      std::array<Vector, 3> m_inverse;
      std::array<Sparse, 3> m_B;
      Eigen::SimplicialLDLT<Sparse> m_solver;
      bool m_analyzed;
      std::vector<Cell> m_cells;
      std::vector<Sample> m_skin;
      std::vector<Tri> m_faces;
  };

}

#endif
