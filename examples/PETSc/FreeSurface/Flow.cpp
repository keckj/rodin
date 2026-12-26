/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include <Rodin/PETSc.h>
#include <Rodin/Solver.h>

#include "Flow.h"

namespace FreeSurface
{
  using namespace Geometry;
  using namespace Variational;
  namespace PET = Rodin::PETSc::Variational;

  /**
   * @brief Homogeneous constraints on a subset of a trial field's DOFs.
   * @tparam Trial Scalar or vector P1 trial function.
   * @tparam Value Corresponding zero function.
   */
  template <class Trial, class Value>
  class Fixed final : public DirichletBCBase<Real>
  {
    public:
      /**
       * @param u Constrained field.
       * @param zero Scalar or vector zero.
       * @param fixed Constrained indices with their values.
       */
      Fixed(const Trial& u, Value zero, const ValueDOFs& fixed)
        : m_u(u),
          m_zero(zero),
          m_dofs(fixed)
      {}

      void assemble() override {}

      const DOFs& getDOFs() const override
      {
        return m_dofs;
      }

      bool isComponent() const override
      {
        return m_u.getFiniteElementSpace().getVectorDimension() > 1;
      }

      const Trial& getOperand() const override
      {
        return m_u;
      }

      const Value& getValue() const override
      {
        return m_zero;
      }

      Fixed* copy() const noexcept override
      {
        return new Fixed(*this);
      }

    private:
      const Trial& m_u;
      Value m_zero;
      DOFs m_dofs;
  };

  Flow::Step Flow::advance(
    MMG::Mesh& mesh, MMG::VectorGridFunction& velocity, Real dt) const
  {
    const auto& V = velocity.getFiniteElementSpace();
    const size_t d = mesh.getSpaceDimension();
    IndexMap<Real> normal;
    for (auto face = mesh.getBoundary(); face; ++face)
    {
      const size_t axis = face->getAttribute().value() - Wall;
      assert(axis < d);
      for (Index i : face->getVertices())
        normal[V.getDOFs(0, i)[axis]] = 0;
    }
    PET::TrialFunction w(V);
    PET::TestFunction z(V);
    Problem extension(w, z);
    RealFunction stiffness = [](const Point& x) {
      return 1 / x.getPolytope().getMeasure();
    };
    extension = Integral(stiffness * Jacobian(w), Jacobian(z)) +
      DirichletBC(w, velocity).on(Interface) + Fixed(w, Zero(d), normal);
    Solver::KSP(extension).solve();

    const auto& speed = w.getSolution();
    // ||dt grad w||_2 <= ||dt grad w||_F < 1 protects every affine simplex.
    constexpr Real maxStrain = 0.4;
    const auto gradient = Jacobian(speed);
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      const Point center(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
      const Real strain = gradient(center).norm();
      if (strain * dt > maxStrain)
        dt = maxStrain / strain;
    }
    Step step{dt, 0, 0};
    for (auto face = mesh.getFace(); face; ++face)
    {
      if (face->getAttribute() != Interface)
        continue;
      for (Index i : face->getVertices())
      {
        for (Index j : V.getDOFs(0, i))
        {
          step.interfaceError =
            std::max(step.interfaceError, std::abs(speed[j] - velocity[j]));
        }
      }
    }
    // Compare the integrated mesh dilation with the actual new measures.
    const auto I = Math::SpatialMatrix<Real>::Identity(d, d);
    Math::Vector<Real> expected(mesh.getCellCount());
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      const Point center(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
      expected[cell->getIndex()] =
        cell->getMeasure() * (I + dt * gradient(center)).determinant();
    }
    mesh.displace(dt * speed);
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      const Real ratio = cell->getMeasure() / expected[cell->getIndex()];
      step.geometricError = std::max(step.geometricError, std::abs(ratio - 1));
    }

    P1 Q(mesh);
    P0g constants(mesh);
    PET::TrialFunction u(V);
    PET::TrialFunction pw(Q), pa(Q);
    PET::TrialFunction gauge(constants);
    PET::TestFunction v(V);
    PET::TestFunction qw(Q), qa(Q);
    PET::TestFunction mean(constants);
    Problem flow(u, pw, pa, gauge, v, qw, qa, mean);

    const auto material = [&](const Point& x) {
      return fluid(x.getPolytope().getAttribute().value());
    };
    RealFunction rho = [&](const Point& x) { return material(x).density; };
    RealFunction mu = [&](const Point& x) { return material(x).viscosity; };
    Math::Vector<Real> acceleration = Math::Vector<Real>::Zero(d);
    acceleration[d - 1] = -gravity;
    const VectorFunction g(acceleration);
    const auto a = velocity - speed;
    const auto transport = Mult(Jacobian(u), a);
    const auto load = (1 / dt) * velocity + g;
    // A common element time scale for the two residual tests.
    const auto streamline = Mult(Jacobian(v), a);
    RealFunction tau = [&](const Point& x) {
      const auto f = material(x);
      const Real h2 = std::pow(x.getPolytope().getMeasure(), 2.0 / d);
      const auto& cell = x.getPolytope();
      const Point center(cell, Polytope::Traits(cell.getGeometry()).getCentroid());
      constexpr Real transient = 4, diffusion = 12, advection = 2;
      return 1 /
        (transient / dt + diffusion * f.viscosity / (f.density * h2) +
          advection * a(center).norm() / std::sqrt(h2));
    };

    // The callable density has unknown order. Integrate both P1 mass
    // terms to degree two, including the old field on the right.
    auto history = Integral(rho * load, v);
    history.setOrder(2);
    auto form = (1 / dt) * Integral(rho * u, v) - history + Integral(rho * transport, v) +
      Integral(mu * (Jacobian(u) + Transpose(Jacobian(u))), Jacobian(v)) +
      Fixed(u, Zero(d), normal);
    // Independent traces. Remove pressure basis functions with empty support.
    const auto pressure = [&](Attribute phase, auto& p, auto& q) {
      IndexMap<Real> inactive;
      for (Index i = 0; i < mesh.getVertexCount(); ++i)
      {
        const auto& star = mesh.getConnectivity().getIncidence({0, d}, i);
        const auto active = [&](Index j) { return mesh.getAttribute(d, j) == phase; };
        if (std::none_of(star.begin(), star.end(), active))
          inactive[Q.getDOFs(0, i)[0]] = 0;
      }
      form = form - Integral(p, Div(v)).over(phase) + Integral(Div(u), q).over(phase) +
        Integral(gauge, q).over(phase) + Integral(p, mean).over(phase) +
        Integral(tau * Grad(p), streamline).over(phase) +
        Integral(tau / rho * Grad(p), Grad(q)).over(phase) +
        Integral(tau * ((1 / dt) * u + transport), Grad(q)).over(phase) -
        Integral(tau * load, Grad(q)).over(phase) + Fixed(p, Zero(), inactive);
    };
    pressure(Water, pw, qw);
    pressure(Air, pa, qa);
    // Test the whole element momentum residual, including the pressure
    // gradient above. Both the load and streamline test are affine.
    auto forcing = Integral(tau * rho * load, streamline);
    forcing.setOrder(2);
    form = form + Integral(tau * rho * ((1 / dt) * u + transport), streamline) - forcing;
    if (tension > 0)
    {
      // The mesh has already moved by dt U on the interface. Linearize
      // the surface term with the remaining trapezoidal increment.
      form = form +
        tension * FaceIntegral(IdentityMatrix(d), Jacobian(v)).over(Interface) +
        (tension * dt / 2) * FaceIntegral(Jacobian(u), Jacobian(v)).over(Interface) -
        (tension * dt / 2) *
          FaceIntegral(Jacobian(velocity).traceOf(Water), Jacobian(v)).over(Interface);
    }
    if (noSlipLids)
      form = form + DirichletBC(u, Zero(d)).on(Wall + d - 1);
    flow = form;
    Solver::KSP(flow).solve();
    const auto& solution = u.getSolution();
    for (Index i = 0; i < V.getSize(); ++i)
      velocity[i] = solution[i];
    return step;
  }
}
