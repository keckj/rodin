/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "Material.h"
#include "../Ball.h"

namespace FreeSurface
{
  struct Material::Solver
  {
    MMG::Mesh mesh;
    Optional<Ball> ball;
    Sparse stiffness, constraints;
    Eigen::SimplicialLDLT<Sparse> inverse;
    Field lifting;
    Eigen::LDLT<Field> schur;
    Optional<Real> interval;
    Real loss;
  };

  Material::~Material() = default;

  Material::Material(Real speed, bool stiff)
    : m_solver(std::make_unique<Solver>()),
      m_speed(speed),
      m_scale(density / (1000 * speed * speed)),
      m_stiff(stiff),
      m_constraint(0),
      m_loss(0),
      m_stored(0),
      m_kinetic(0),
      m_work(0),
      m_jmin(1),
      m_momentum(0),
      m_bisections(0)
  {
    auto& s = *m_solver;
    s.mesh.load("../../../ball4h.mesh", IO::FileFormat::MEDIT);
    s.ball.emplace(s.mesh, true, 0, 64, stiff ? 0 : 6, 6);
    auto& ball = *s.ball;
    reference = x = ball.m_X;
    faces = ball.m_faces;
    v = Field::Zero(3, x.cols());
    mass = density / 1000 * ball.m_mass;
    if (stiff)
    {
      constexpr Real steelMass = .001397, steelRadius = .0035;
      mass *= steelMass / (2 * 1000 * std::pow(steelRadius, 3) * mass.sum());
    }
  }

  void Material::linearize(Real step)
  {
    auto& s = *m_solver;
    auto& ball = *s.ball;
    const Index n = x.size();
    if (!s.interval)
    {
      // Dimensionless small-strain Hessian at F=I, in local column-major
      // coordinates. Restrict variations to the symmetry subspace.
      const Real scale = modulus / (1000 * m_speed * m_speed);
      std::vector<Math::SparseTriplet<Real>> stiffness, volume;
      for (const auto& cell : ball.m_cells)
      {
        for (Index a = 0; a < 4; ++a)
        {
          const Vec g = cell.gradient.col(a);
          const Index i = cell.nodes[a];
          for (Index p = 0; p < 3; ++p)
          {
            if (ball.m_inverse[p][i] == 0)
              continue;
            volume.emplace_back(3 * i + p, cell.group, cell.volume * g[p]);
            for (Index b = 0; b < 4; ++b)
            {
              const Vec h = cell.gradient.col(b);
              const Index j = cell.nodes[b];
              for (Index q = 0; q < 3; ++q)
              {
                if (ball.m_inverse[q][j] == 0)
                  continue;
                stiffness.emplace_back(3 * i + p, 3 * j + q,
                  scale * cell.volume *
                    ((p == q ? g.dot(h) : 0) + g[q] * h[p] + ball.m_bulk * g[p] * h[q]));
              }
            }
          }
        }
      }
      s.stiffness.resize(n, n);
      s.stiffness.setFromTriplets(stiffness.begin(), stiffness.end());
      s.constraints.resize(n, ball.m_volume.size());
      s.constraints.setFromTriplets(volume.begin(), volume.end());
    }
    Sparse A = (step * step) * s.stiffness;
    for (Index i = 0; i < n; ++i)
      A.coeffRef(i, i) += mass[i / 3];
    s.inverse.compute(A);
    if (s.inverse.info() != Eigen::Success)
      Alert::Exception() << "Stiff tangent factorization failed." << Alert::Raise;
    s.lifting = s.inverse.solve(Field(s.constraints));
    s.schur.compute(s.constraints.transpose() * s.lifting);
    if (!s.schur.isPositive())
      Alert::Exception() << "Stiff constraint factorization failed." << Alert::Raise;
    s.interval = step;
  }

  void Material::verify()
  {
    constexpr Real step = .01; // W2 water time unit.
    linearize(step);
    const auto& s = *m_solver;
    const auto& ball = *s.ball;
    Field direction = x;
    for (Index i = 0; i < mass.size(); ++i)
    {
      for (Index d = 0; d < 3; ++d)
        direction(d, i) = ball.m_inverse[d][i] ? std::sin(Real(3 * i + d)) : 0;
    }
    const Vector trial = direction.reshaped();
    const Vector exact = s.stiffness * trial * (1000 * m_speed * m_speed / modulus);
    const Vector volume = s.constraints.transpose() * trial;
    std::cout << "epsilon,stress_error,volume_error" << std::endl;
    // At 1e-6 the local gradient perturbation is much smaller than one,
    // yet well resolved in double precision.
    for (Real epsilon : {1.e-5, 1.e-6})
    {
      Field residual = Field::Zero(3, x.cols());
      Vector change = Vector::Zero(volume.size());
      for (Real sign : {-1., 1.})
      {
        const Field point = x + sign * epsilon * direction;
        for (const auto& cell : ball.m_cells)
        {
          const Tensor F = cell.deformation(point);
          const Real J = F.determinant();
          const Tensor P =
            F + ((ball.m_bulk / 4) * (2 * J - 1 - 1 / (J * J)) - 1 / J) * cof(F);
          change[cell.group] += sign * cell.volume * J;
          for (Index j = 0; j < 4; ++j)
          {
            residual.col(cell.nodes[j]) += sign * cell.volume * P * cell.gradient.col(j);
          }
        }
      }
      for (Index i = 0; i < mass.size(); ++i)
      {
        if (ball.m_inverse[1][i] == 0)
          residual(1, i) = 0;
      }
      const Real stressError =
        (Vector(residual.reshaped()) / (2 * epsilon) - exact).norm() / exact.norm();
      const Real constraintError =
        (change / (2 * epsilon) - volume).norm() / volume.norm();
      std::cout << epsilon << ',' << stressError << ',' << constraintError << std::endl;
      if (epsilon == 1.e-6 && !(std::max(stressError, constraintError) < 1.e-7))
        Alert::Exception() << "Tangent mismatch." << Alert::Raise;
    }
  }

  void Material::trial(const Field& impulse, Real dt)
  {
    auto& s = *m_solver;
    auto& ball = *s.ball;
    s.loss = 0;
    if (m_stiff)
    {
      if (!s.interval || dt != *s.interval)
        linearize(dt);
      Field rhs = (x - reference + dt * v) * mass.asDiagonal() + dt * impulse;
      for (Index j = 0; j < mass.size(); ++j)
      {
        if (ball.m_inverse[1][j] == 0)
          rhs(1, j) = 0;
      }
      Vector d = s.inverse.solve(Vector(rhs.reshaped()));
      const Vector pressure = s.schur.solve(s.constraints.transpose() * d);
      d -= s.lifting * pressure;
      y = reference + d.reshaped(3, x.cols());
      u = (y - x) / dt;
      const Vector increment = (y - x).reshaped();
      s.loss = ((u - v).colwise().squaredNorm().dot(mass) +
                 increment.dot(s.stiffness * increment)) /
        2;
      return;
    }
    const Real delta = dt * wave / m_speed;
    Field load = impulse;
    for (Index d = 0; d < 3; ++d)
    {
      load.row(d).array() *=
        ball.m_inverse[d].transpose().array() * (1000 / density * m_speed / wave / delta);
    }
    // E1 midpoint cap, recovering dyadic subdivisions on aligned ticks.
    constexpr Real cap = 12.5e-6;
    constexpr Index subdivisions = 1024;
    const Index steps =
      std::max<Index>(1, std::ceil((dt * radius / m_speed) / cap - 1.e-10));
    const Index ticks = steps * subdivisions;
    Index span = subdivisions;
    y = x;
    u = v * (m_speed / wave);
    for (Index j = 0; j < ticks;)
    {
      Field stage;
      Index iterations;
      Real change;
      if (!ball.advance(
            y, u, load, delta * span / ticks, s.loss, iterations, change, stage))
      {
        if (span == 1)
          Alert::Exception() << "Exhausted material bisections." << Alert::Raise;
        span /= 2;
        ++m_bisections;
        continue;
      }
      j += span;
      if (span < subdivisions && j % (2 * span) == 0)
        span *= 2;
    }
    u *= wave / m_speed;
    s.loss *= m_scale * wave * wave;
  }

  void Material::accept(const Field& impulse, Real dt)
  {
    auto& s = *m_solver;
    const auto& ball = *s.ball;
    m_work += impulse.cwiseProduct(y - x).sum() / dt;
    m_loss += s.loss;
    m_kinetic = u.colwise().squaredNorm().dot(mass) / 2;
    m_momentum = std::hypot(u.row(0).dot(mass), u.row(2).dot(mass));
    m_jmin = std::numeric_limits<Real>::max();
    m_stored = ball.m_selfEnergy;
    ball.integrate([&](const auto& cell) {
      const Tensor F = cell.deformation(y);
      const Real J = F.determinant();
      if (!(J > 0))
        Alert::Exception() << "Nonpositive material Jacobian." << Alert::Raise;
      m_jmin = std::min(m_jmin, J);
      m_stored += cell.volume *
        ((F.squaredNorm() - 3) / 2 - std::log(J) +
          ball.m_bulk * (J - 1) * (J - 1) * (1 + 1 / J) / 4);
      return true;
    });
    m_stored *= m_scale * wave * wave;
    if (m_stiff)
    {
      const Vector d = (y - reference).reshaped();
      m_stored = d.dot(s.stiffness * d) / 2;
    }
    x = y;
    v = u;
  }

  void Material::project()
  {
    auto& ball = *m_solver->ball;
    auto& B = ball.m_B;
    for (auto& b : B)
      std::fill_n(b.valuePtr(), b.nonZeros(), 0.);
    for (const auto& cell : ball.m_cells)
    {
      const Tensor C = cof(cell.deformation(x));
      for (Index i = 0; i < cell.nodes.size(); ++i)
      {
        const Vec b = cell.volume * C * cell.gradient.col(i);
        for (Index j = 0; j < 3; ++j)
          B[j].valuePtr()[cell.entries[i]] += b[j];
      }
    }
    Sparse S(ball.m_volume.size(), ball.m_volume.size());
    for (Index j = 0; j < 3; ++j)
      S += Sparse(B[j].transpose() * (ball.m_inverse[j].asDiagonal() * B[j]));
    m_solver->inverse.compute(S);
    if (m_solver->inverse.info() != Eigen::Success)
      Alert::Exception() << "Film volume constraints are singular." << Alert::Raise;
  }

  Field Material::response(const Field& impulse, Real* constraintWork) const
  {
    const auto& ball = *m_solver->ball;
    Vector rhs = Vector::Zero(ball.m_volume.size());
    Field jump = impulse;
    for (Index d = 0; d < 3; ++d)
    {
      jump.row(d).array() *= ball.m_inverse[d].transpose().array();
      rhs += ball.m_B[d].transpose() * jump.row(d).transpose();
    }
    const Vector pressure = m_solver->inverse.solve(rhs);
    for (Index d = 0; d < 3; ++d)
    {
      const Vector force = ball.m_B[d] * pressure;
      jump.row(d).array() -= (ball.m_inverse[d].array() * force.array()).transpose();
      // The midpoint scheme enforces a volume secant. Its endpoint
      // velocity can have a component along the instantaneous constraint.
      if (constraintWork)
      {
        *constraintWork -=
          force.dot(v.row(d).transpose() + (500 / density) * jump.row(d).transpose());
      }
    }
    return jump * (1000 / density);
  }

  void Material::kick(const Field& impulse)
  {
    const Field jump = response(impulse, &m_constraint);
    m_work += impulse.cwiseProduct(v + jump / 2).sum();
    v += jump;
    m_kinetic = v.colwise().squaredNorm().dot(mass) / 2;
    m_momentum = std::hypot(v.row(0).dot(mass), v.row(2).dot(mass));
  }

  void Material::record(bool header, std::ostream& out) const
  {
    if (header)
    {
      out << ",bodyMass,low,compression,maxDisp,minJ,solidK,stored,solidLoss,shapeWork,"
             "shapeDE,shapeDP,bisections,constraintWork";
      return;
    }
    out << ',' << 2 * mass.sum() << ',' << x.row(2).minCoeff() << ','
        << 1 - (x.row(2).maxCoeff() - x.row(2).minCoeff()) / 2 << ','
        << (x - reference).colwise().norm().maxCoeff() << ',' << m_jmin << ','
        << 2 * m_kinetic << ',' << 2 * m_stored << ',' << 2 * m_loss << ',' << 2 * m_work
        << ',' << 2 * (m_kinetic + m_stored + m_loss - m_work - m_constraint) << ','
        << 2 * m_momentum << ',' << m_bisections << ',' << 2 * m_constraint;
  }
}
