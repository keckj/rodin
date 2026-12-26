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
   * @brief Prescribed values on a subset of a trial field's DOFs.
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
    MMG::Mesh& mesh, MMG::VectorGridFunction& velocity, Real dt, const Rubber* body) const
  {
    const auto& V = velocity.getFiniteElementSpace();
    const size_t d = mesh.getSpaceDimension();
    if (body &&
      (d != 2 || body->areaPenalty < 0 ||
        !(dt > 0 && body->shear > 0 && body->material.density > 0) ||
        (body->theta != 0.5 && body->theta != 1) ||
        &body->reference.getFiniteElementSpace() != &V))
    {
      Alert::Exception() << "Expected a planar solid and midpoint or Euler."
                         << Alert::Raise;
    }

    bool closed = true;
    IndexMap<Real> normal;
    for (auto face = mesh.getBoundary(); face; ++face)
    {
      const auto tag = face->getAttribute().value();
      if (tag == Skin || tag == Outlet)
      {
        closed = false;
        continue;
      }
      if (tag < Wall || tag >= Wall + d)
        Alert::Exception() << "Unknown boundary " << tag << Alert::Raise;
      for (Index i : face->getVertices())
        normal[V.getDOFs(0, i)[tag - Wall]] = 0;
    }

    Step step{};
    MMG::VectorGridFunction speed(velocity);
    auto fixed = normal;
    if (body)
    {
      for (auto c = mesh.getCell(); c; ++c)
      {
        if (c->getAttribute() != Solid)
          continue;
        for (Index i : c->getVertices())
        {
          for (Index j : V.getDOFs(0, i))
            fixed[j] = velocity[j];
        }
      }
    }
    if (fixed.size() < V.getSize())
    {
      PET::TrialFunction w(V);
      PET::TestFunction z(V);
      Problem extension(w, z);
      RealFunction stiffness = [](const Point& x) {
        return 1 / x.getPolytope().getMeasure();
      };
      extension = Integral(stiffness * Jacobian(w), Jacobian(z)) +
        DirichletBC(w, velocity).on(Interface) + Fixed(w, Zero(d), fixed);
      Solver::KSP(extension).solve();
      for (Index i = 0; i < V.getSize(); ++i)
        speed[i] = w.getSolution()[i];
      if (body)
      {
        // Enforce a = 0 exactly throughout the solid, including its trace.
        for (const auto& [i, value] : fixed)
          speed[i] = value;
      }
    }
    const auto I = Math::SpatialMatrix<Real>::Identity(d, d);
    if (!body)
    {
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
    }
    step.dt = dt;
    const Real theta = body ? body->theta : 1, interval = theta * dt;
    P1 Q(mesh);
    P0g constants(mesh);
    PET::TrialFunction u(V);
    PET::TrialFunction pw(Q), pa(Q), ps(Q);
    PET::TrialFunction gauge(constants);
    PET::TestFunction v(V);
    PET::TestFunction qw(Q), qa(Q), qs(Q);
    PET::TestFunction mean(constants);
    Problem flow(u, pw, pa, ps, gauge, v, qw, qa, qs, mean);
    const auto& labels = body ? body->reference : velocity;
    const auto map = Jacobian(labels);
    const auto material = [&](const Point& x) {
      const auto tag = x.getPolytope().getAttribute().value();
      if (tag == Solid && !body)
        Alert::Exception() << "Solid cell without reference map." << Alert::Raise;
      return tag == Solid ? body->material : fluid(tag);
    };
    RealFunction rho = [&](const Point& x) {
      const Real density = material(x).density;
      return x.getPolytope().getAttribute() == Solid ? density * map(x).determinant()
                                                     : density;
    };
    RealFunction mu = [&](const Point& x) { return material(x).viscosity; };
    Math::Vector<Real> acceleration = Math::Vector<Real>::Zero(d);
    acceleration[d - 1] = -gravity;
    const VectorFunction g(acceleration);
    const auto a = velocity - speed;
    const auto transport = Mult(Jacobian(u), a);
    const auto load = (1 / interval) * velocity + g;
    RealFunction tau = [&](const Point& x) {
      const auto f = material(x);
      const Real h2 = std::pow(x.getPolytope().getMeasure(), 2.0 / d);
      constexpr Real transient = 4, diffusion = 12;
      return 1 / (transient / interval + diffusion * f.viscosity / (f.density * h2));
    };

    auto history = Integral(rho * load, v);
    history.setOrder(2);
    auto form = (1 / interval) * Integral(rho * u, v) - history +
      Integral(rho * transport, v) +
      Integral(mu * (Jacobian(u) + Transpose(Jacobian(u))), Jacobian(v)) +
      Fixed(u, Zero(d), normal);
    // Skew transport in a moving air layer, with ambient inflow at rest.
    const BoundaryNormal outward(mesh);
    RealFunction exitFlux = [&](const Point& x) {
      return (air.density / 2) * std::max(Real(0), a(x).dot(outward(x)));
    };
    if (body && body->wallStiffness)
    {
      auto flux = BoundaryIntegral(exitFlux * u, v);
      flux.setOrder(3);
      form = form - 0.5 * Integral(rho * transport, v).over(Air) -
        0.5 * Integral(rho * u, Mult(Jacobian(v), a)).over(Air) +
        0.5 * Integral(rho * Trace(Jacobian(speed)) * u, v).over(Air) + flux.over(Outlet);
    }
    const auto pressure = [&](Attribute phase, auto& p, auto& q) {
      IndexMap<Real> inactive;
      for (Index i = 0; i < mesh.getVertexCount(); ++i)
      {
        const auto& star = mesh.getConnectivity().getIncidence({0, d}, i);
        const auto active = [&](Index j) { return mesh.getAttribute(d, j) == phase; };
        if (std::none_of(star.begin(), star.end(), active))
          inactive[Q.getDOFs(0, i)[0]] = 0;
      }
      form = form + Fixed(p, Zero(), inactive);
      if (inactive.size() == Q.getSize())
        return;
      if (closed)
        form = form + Integral(gauge, q).over(phase) + Integral(p, mean).over(phase);
      if (phase != Solid)
      {
        form = form - Integral(p, Div(v)).over(phase) + Integral(Div(u), q).over(phase) +
          Integral(tau / rho * Grad(p), Grad(q)).over(phase) +
          Integral(tau * ((1 / interval) * u + transport), Grad(q)).over(phase) -
          Integral(tau * load, Grad(q)).over(phase);
      }
    };
    pressure(Water, pw, qw);
    pressure(Air, pa, qa);
    pressure(Solid, ps, qs);
    if (!closed)
      form = form + Integral(gauge, mean);
    form = form + (dt / 2) * Integral(rho * transport, Mult(Jacobian(v), a));
    if (tension > 0)
    {
      form = form +
        tension * FaceIntegral(IdentityMatrix(d), Jacobian(v)).over(Interface) +
        (tension * dt) * FaceIntegral(Jacobian(u), Jacobian(v)).over(Interface);
    }
    if (noSlipLids)
      form = form + DirichletBC(u, Zero(d)).on(Wall + d - 1);
    if (!body)
    {
      flow = form;
      Solver::KSP(flow).solve();
      for (Index i = 0; i < V.getSize(); ++i)
        velocity[i] = u.getSolution()[i];
      return step;
    }

    // Relative to the current triangle, the exact 2D Piola force is
    // G [(I + theta dt L) B / J - cof(I + theta dt L)].
    const Real G = body->shear;
    MatrixFunction metric(d, d, [&](const Point& x) {
      const auto F = map(x).inverse();
      return (F * F.transpose()) * map(x).determinant();
    });
    MatrixFunction initial(d, d, [&](const Point& x) { return metric(x) - I; });
    // cof L = tr(L) I - L^T in two dimensions.
    form = form + G * Integral(initial, Jacobian(v)).over(Solid) +
      (interval * G) *
        Integral(Jacobian(u) * metric + Transpose(Jacobian(u)), Jacobian(v)).over(Solid) -
      (interval * G) * Integral(Div(u), Div(v)).over(Solid);
    // A small fraction of the inertial time scale damps equal-order pressure
    // modes. The energy ledger includes the resulting pressure work.
    constexpr Real filtering = 1.e-5;
    const Real alpha = filtering * interval / body->material.density;
    form = form + alpha * Integral(Grad(ps), Grad(qs)).over(Solid);

    MMG::VectorGridFunction stage(velocity);
    const auto gradient = Jacobian(stage);
    MatrixFunction cofactor(d, d, [&](const Point& x) {
      const auto L = gradient(x);
      return I + (dt / 2) * (L.trace() * I - L.transpose());
    });
    const Math::Vector<Real> up = Math::Vector<Real>::Unit(d, 1);
    const VectorFunction vertical(up);
    // Integrate the wall potential on the material skin, using a secant
    // across activation and release. A purely normal force permits slip.
    const auto weight = [&](const Point& x) {
      const auto& edge = x.getPolytope();
      const auto& ids = edge.getVertices();
      Math::SpatialPoint t{0, 0};
      for (size_t j = 0; j < d; ++j)
        t[j] = labels[V.getDOFs(0, ids[1])[j]] - labels[V.getDOFs(0, ids[0])[j]];
      return *body->wallStiffness * t.norm() / edge.getMeasure();
    };
    const auto negative = [](Real y) { return std::min(y, Real(0)); };
    RealFunction tangent = [&](const Point& x) {
      const Real y = x.y(), h = dt * stage(x).y(), b = y + h;
      if (y <= 0 && b <= 0)
        return weight(x) / 2;
      if (y >= 0 && b >= 0)
        return Real(0);
      const Real r = y / h;
      return weight(x) * (b < 0 ? 1 - r * r : r * r) / 2;
    };
    RealFunction force = [&](const Point& x) {
      const Real y = x.y(), h = dt * stage(x).y(), b = y + h;
      if (y * b >= 0)
        return weight(x) * negative(y);
      return weight(x) * (negative(b) * negative(b) - negative(y) * negative(y)) /
        (2 * h) -
        tangent(x) * h;
    };
    // Update the area gradient and the contact set together.
    constexpr size_t limit = 20;
    constexpr Real relative = 1.e-8; // Stage tolerance relative to wave or flow speed.
    for (;;)
    {
      auto system = form - Integral(ps * cofactor, Jacobian(v)).over(Solid) +
        Integral(Dot(cofactor, Jacobian(u)), qs).over(Solid);
      if (body->areaPenalty > 0)
      {
        // Midpoint variation of K (J-1)^2 / 2, freezing only the cofactor.
        RealFunction bulk = [&](const Point& x) {
          return body->bulk() * (1 / map(x).determinant() - 1);
        };
        RealFunction modulus = [&](const Point& x) {
          return (dt / 2) * body->bulk() / map(x).determinant();
        };
        system = system + Integral(bulk * cofactor, Jacobian(v)).over(Solid) +
          Integral(modulus * Dot(cofactor, Jacobian(u)), Dot(cofactor, Jacobian(v)))
            .over(Solid);
      }
      if (body->wallStiffness)
      {
        auto contact = FaceIntegral(force, Dot(vertical, v));
        contact.setOrder(2);
        system = system + contact.over(Skin) +
          dt * FaceIntegral(tangent * Dot(vertical, u), Dot(vertical, v)).over(Skin);
      }
      flow = system;
      Solver::KSP(flow).solve();
      ++step.iterations;
      Real change = 0, scale = std::sqrt(G / body->material.density);
      for (Index i = 0; i < V.getSize(); ++i)
      {
        const Real value = u.getSolution()[i];
        change = std::max(change, std::abs(value - stage[i]));
        scale = std::max(scale, std::abs(value));
        stage[i] = value;
      }
      if (change <= relative * scale)
        break;
      if (step.iterations == limit)
      {
        Alert::Exception() << "Unconverged stage, change " << change / scale
                           << Alert::Raise;
      }
    }
    const auto pressureGradient = Grad(ps.getSolution());
    const auto airGradient = Grad(pa.getSolution()),
               waterGradient = Grad(pw.getSolution());
    const auto meshGradient = Jacobian(speed);
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      const Point x(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
      const Real area = cell->getMeasure();
      const auto L = gradient(x);
      step.viscous += dt * area * mu(x) * (L + L.transpose()).squaredNorm() / 2;
      if (cell->getAttribute() == Solid)
      {
        step.pressureWork += dt * area * alpha * pressureGradient(x).squaredNorm();
        if (theta == 1)
        {
          // Backward Euler loses both velocity and deformation increments.
          const auto H = dt * L * map(x).inverse();
          step.timeLoss +=
            G * area * map(x).determinant() * (H.squaredNorm() / 2 - H.determinant());
          const auto& rule = QF::QuadratureFormula::get(2, cell->getGeometry());
          const auto& points = cell->getQuadrature(rule);
          for (size_t j = 0; j < points.getSize(); ++j)
          {
            const auto& y = points.getPoint(j);
            step.timeLoss += rule.getWeight(j) * y.getDistortion() * rho(x) *
              (stage(y) - velocity(y)).squaredNorm() / 2;
          }
        }
      }
      else
      {
        const auto& rule = QF::QuadratureFormula::get(2, cell->getGeometry());
        const auto& points = cell->getQuadrature(rule);
        for (size_t j = 0; j < points.getSize(); ++j)
        {
          const auto& y = points.getPoint(j);
          const Real w = rule.getWeight(j) * y.getDistortion() * rho(x);
          const auto conv = L * a(y);
          const auto dp = cell->getAttribute() == Air ? airGradient(x) : waterGradient(x);
          const auto residual =
            (stage(y) - velocity(y)) / interval + conv - g(y) + dp / rho(x);
          step.fluidPressure += dt * w * tau(x) * dp.dot(residual) / rho(x);
          step.transport += dt * w *
            (body->wallStiffness && cell->getAttribute() == Air
                ? meshGradient(x).trace() * stage(y).squaredNorm() / 2
                : stage(y).dot(conv));
          step.streamline += w * (dt * dt / 2) * conv.squaredNorm();
        }
      }
    }
    if (body->wallStiffness)
    {
      for (auto e = mesh.getFace(); e; ++e)
      {
        if (e->getAttribute() == Outlet)
        {
          const auto& rule = QF::QuadratureFormula::get(3, e->getGeometry());
          const auto& points = e->getQuadrature(rule);
          for (size_t j = 0; j < points.getSize(); ++j)
          {
            const auto& x = points.getPoint(j);
            step.outflow += dt * rule.getWeight(j) * x.getDistortion() * exitFlux(x) *
              stage(x).squaredNorm();
          }
        }
        if (e->getAttribute() != Skin)
          continue;
        const auto& rule = QF::QuadratureFormula::get(2, e->getGeometry());
        const auto& points = e->getQuadrature(rule);
        for (size_t j = 0; j < points.getSize(); ++j)
        {
          const auto& x = points.getPoint(j);
          const Real w = rule.getWeight(j) * x.getDistortion();
          const Real h = dt * stage(x).y(), b = negative(x.y() + h);
          step.contactEnergy += w * weight(x) * b * b / 2;
          step.contactWork += w * (force(x) + tangent(x) * h) * h;
        }
      }
    }
    MMG::VectorGridFunction motion(speed);
    for (auto c = mesh.getCell(); c; ++c)
    {
      if (c->getAttribute() != Solid)
        continue;
      for (Index i : c->getVertices())
      {
        for (Index j : V.getDOFs(0, i))
          motion[j] = stage[j];
      }
    }
    for (Index i = 0; i < V.getSize(); ++i)
      velocity[i] += (stage[i] - velocity[i]) / theta;
    const auto moveGradient = Jacobian(motion);
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      if (cell->getAttribute() == Solid)
        continue;
      const auto& rule = QF::QuadratureFormula::get(2, cell->getGeometry());
      const auto& points = cell->getQuadrature(rule);
      for (size_t j = 0; j < points.getSize(); ++j)
      {
        const auto& x = points.getPoint(j);
        step.dilation += rule.getWeight(j) * x.getDistortion() * rho(x) *
          velocity(x).squaredNorm() * ((I + dt * moveGradient(x)).determinant() - 1) / 2;
      }
    }
    mesh.displace(dt * motion);
    return step;
  }
}
