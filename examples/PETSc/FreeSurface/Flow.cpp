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
   * @tparam Trial Scalar or vector trial function.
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

      /**
       * @param u Slave field at the fluid end of a cut.
       * @param zero Placeholder for the homogeneous offset.
       * @param rows Interpolation from material endpoints and the slip variable.
       * @param master Trial field supplying the columns.
       */
      Fixed(const Trial& u, Value zero, const IdentifiedDOFs& rows,
        const FormLanguage::Base& master)
        : m_u(u),
          m_zero(zero),
          m_dofs(rows),
          m_master(master.getUUID())
      {}

      Optional<Identifiable::UUID> getValueUUID() const override
      {
        return m_master;
      }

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
      Optional<Identifiable::UUID> m_master;
  };

  Flow::Step Flow::advance(
    MMG::Mesh& mesh, MMG::VectorGridFunction& velocity, Real dt, const Rubber* body) const
  {
    const auto& V = velocity.getFiniteElementSpace();
    const size_t d = mesh.getSpaceDimension();
    if (body &&
      (d != 2 || !(dt > 0 && body->shear > 0 && body->material.density > 0) ||
        &body->reference.getFiniteElementSpace() != &V))
    {
      Alert::Exception() << "Expected a planar solid with positive coefficients."
                         << Alert::Raise;
    }

    const auto* cuts = body ? body->cuts : nullptr;
    bool closed = true;
    IndexMap<Real> normal;
    for (auto face = mesh.getBoundary(); face; ++face)
    {
      const auto tag = face->getAttribute().value();
      if (tag == Skin || tag == Contact || tag == Outlet)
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
          const auto& S = body->velocity.getFiniteElementSpace();
          for (size_t j = 0; j < d; ++j)
            fixed[V.getDOFs(0, i)[j]] = body->velocity[S.getDOFs(0, i)[j]];
        }
      }
    }
    // Transport each subdivision affinely with its parent simplex.
    const auto prolong = [&](auto& w) {
      if (!cuts)
        return;
      for (const auto& [k, edge] : *cuts)
      {
        const auto [i, j, r, skin] = edge;
        for (Index a = 0; a < d; ++a)
        {
          w[V.getDOFs(0, k)[a]] =
            (1 - r) * w[V.getDOFs(0, i)[a]] + r * w[V.getDOFs(0, j)[a]];
        }
      }
    };
    if (cuts)
    {
      IndexSet skin;
      for (auto e = mesh.getFace(); e; ++e)
      {
        if (e->getAttribute() != Skin)
          continue;
        for (Index i : e->getVertices())
          skin.insert(i);
      }
      // Allow the contact line to slide across the material mesh. Outside
      // this collar use the fluid trace as in the fitted ALE predictor.
      constexpr Real collar = 3;
      for (auto e = mesh.getFace(); e; ++e)
      {
        if (e->getAttribute() != Interface)
          continue;
        for (Index i : e->getVertices())
        {
          const auto x = mesh.getVertexCoordinates(i);
          if (std::ranges::any_of(skin, [&](Index j) {
                return (x - mesh.getVertexCoordinates(j)).norm() < collar * body->spacing;
              }))
            continue;
          for (Index j : V.getDOFs(0, i))
            fixed.try_emplace(j, velocity[j]);
        }
      }
      for (auto face = mesh.getBoundary(); face; ++face)
      {
        if (face->getAttribute() != Outlet)
          continue;
        for (Index i : face->getVertices())
          fixed[V.getDOFs(0, i)[1]] = 0;
      }
      for (const auto& [k, edge] : *cuts)
      {
        if (!edge.skin)
          continue;
        for (Index a = 0; a < d; ++a)
        {
          fixed[V.getDOFs(0, k)[a]] = (1 - edge.r) * fixed.at(V.getDOFs(0, edge.i)[a]) +
            edge.r * fixed.at(V.getDOFs(0, edge.j)[a]);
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
      auto laplace =
        Integral(stiffness * Jacobian(w), Jacobian(z)) + Fixed(w, Zero(d), fixed);
      if (cuts)
        extension = laplace;
      else
        extension = laplace + DirichletBC(w, velocity).on(Interface);
      Solver::KSP(extension).solve();
      for (Index i = 0; i < V.getSize(); ++i)
        speed[i] = w.getSolution()[i];
      if (body)
      {
        // Material velocity at the skin, including when the fluid slips.
        for (const auto& [i, value] : fixed)
          speed[i] = value;
      }
    }
    prolong(speed);
    const auto I = Math::SpatialMatrix<Real>::Identity(d, d);
    if (!body || cuts)
      dt = strainLimit(mesh, Jacobian(speed), dt);
    if (!body)
    {
      const auto gradient = Jacobian(speed);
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
    // Keep the extension on the entire box. Only water carries momentum
    // under ambient traction, which also fixes its pressure datum.
    const bool freeSurface = air.density == 0;
    if (freeSurface)
    {
      closed = false;
      for (Index i = 0; i < mesh.getVertexCount(); ++i)
      {
        if (supports(mesh, i, Water) || (body && supports(mesh, i, Solid)) ||
          (cuts && cuts->count(i) && cuts->at(i).skin))
          continue;
        for (Index j : V.getDOFs(0, i))
          normal[j] = 0;
      }
    }
    const Real theta = body && !cuts ? 0.5 : 1, interval = theta * dt;
    const Real half = dt / 2;
    P1 Q(mesh);
    P0g constants(mesh);
    PET::TrialFunction u(V);
    PET::TrialFunction pw(Q), pa(Q);
    PET::TrialFunction gauge(constants);
    PET::TestFunction v(V);
    PET::TestFunction qw(Q), qa(Q);
    PET::TestFunction mean(constants);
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
      return x.getPolytope().getAttribute() == Solid ? 0. : density;
    };
    RealFunction mu = [&](const Point& x) {
      return x.getPolytope().getAttribute() == Solid ? 0. : material(x).viscosity;
    };
    Math::Vector<Real> acceleration = Math::Vector<Real>::Zero(d);
    acceleration[d - 1] = -gravity;
    const VectorFunction g(acceleration);
    const auto a = velocity - speed;
    const auto transport = Mult(Jacobian(u), a);
    const auto load = (1 / interval) * velocity + g;
    // A common element time scale for the two residual tests.
    const auto streamline = Mult(Jacobian(v), a);
    // At a sliding cut a vanishing triangle area must not switch off
    // streamline control. Retain the directional penalty on its support.
    const auto cut = [&](const Point& x) {
      return cuts && std::ranges::any_of(x.getPolytope().getVertices(),
                       [&](Index j) { return cuts->count(j); });
    };
    RealFunction tau = [&](const Point& x) {
      const auto f = material(x);
      if (f.density == 0)
        return Real(0);
      const Real h2 = std::pow(x.getPolytope().getMeasure(), 2.0 / d);
      const auto& cell = x.getPolytope();
      const Point center(cell, Polytope::Traits(cell.getGeometry()).getCentroid());
      constexpr Real transient = 4, diffusion = 12, advection = 2;
      return 1 /
        (transient / interval + diffusion * f.viscosity / (f.density * h2) +
          ((body && !cuts) || cut(x) ? 0 : advection * a(center).norm() / std::sqrt(h2)));
    };
    RealFunction supg = [&](const Point& x) { return cut(x) ? 0 : tau(x); };
    RealFunction penalty = [&](const Point& x) { return cut(x) ? half : 0; };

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
        if ((freeSurface && phase == Air) || !supports(mesh, i, phase))
          inactive[Q.getDOFs(0, i)[0]] = 0;
      }
      if (inactive.size() != Q.getSize())
      {
        form = form - Integral(p, Div(v)).over(phase) + Integral(Div(u), q).over(phase);
        if (closed)
          form = form + Integral(gauge, q).over(phase) + Integral(p, mean).over(phase);
        if (!body || cuts)
          form = form + Integral(supg * Grad(p), streamline).over(phase);
        form = form + Integral(tau / rho * Grad(p), Grad(q)).over(phase) +
          Integral(tau * ((1 / interval) * u + transport), Grad(q)).over(phase) -
          Integral(tau * load, Grad(q)).over(phase);
      }
      form = form + Fixed(p, Zero(), inactive);
    };
    pressure(Water, pw, qw);
    if (!freeSurface || body)
      pressure(Air, pa, qa);
    if (body && !closed && (!body->tow || body->rigid))
      form = form + Integral(gauge, mean);
    if (body && !cuts)
      form = form + (dt / 2) * Integral(rho * transport, streamline);
    else
    {
      auto forcing = Integral(supg * rho * load, streamline);
      forcing.setOrder(2);
      form = form + Integral(supg * rho * ((1 / interval) * u + transport), streamline) -
        forcing;
      if (cuts)
        form = form + Integral(penalty * rho * transport, streamline);
    }
    // The local dual of the two edge hats integrates the tangent jump at
    // interior vertices. There is no prescribed contact-angle force.
    IndexMap<size_t> degree;
    VectorFunction curvature(d, [&](const Point& x) -> Math::SpatialPoint {
      const auto& edge = x.getPolytope();
      const auto& ids = edge.getVertices();
      const Real t = x.getReferenceCoordinates()[0];
      const Real a = degree.at(ids[0]) > 1 ? 4 - 6 * t : 0;
      const Real b = degree.at(ids[1]) > 1 ? 6 * t - 2 : 0;
      return ((b - a) / std::pow(edge.getMeasure(), 2)) *
        (mesh.getVertexCoordinates(ids[1]) - mesh.getVertexCoordinates(ids[0]));
    });
    if (tension > 0 && cuts)
    {
      for (auto e = mesh.getFace(); e; ++e)
      {
        if (e->getAttribute() == Interface)
        {
          for (Index i : e->getVertices())
            ++degree[i];
        }
      }
      auto capillary = FaceIntegral(curvature, v);
      capillary.setOrder(2);
      form = form + tension * capillary.over(Interface);
    }
    else if (tension > 0)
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
    if (!body)
    {
      if (freeSurface)
      {
        Problem flow(u, pw, v, qw);
        flow = form;
        Solver::KSP(flow).solve();
      }
      else
      {
        Problem flow(u, pw, pa, gauge, v, qw, qa, mean);
        flow = form;
        Solver::KSP(flow).solve();
      }
      for (Index i = 0; i < V.getSize(); ++i)
        velocity[i] = u.getSolution()[i];
      return step;
    }

    const auto& S = body->velocity.getFiniteElementSpace();
    P0<Math::SpatialVector<Real>, Mesh<Context::Local>> D(mesh, d + 1);
    PET::TrialFunction U(S);
    PET::TestFunction Z(S);
    PET::TrialFunction p(D);
    PET::TestFunction q(D);
    VectorP1<Mesh<Context::Local>> T(mesh, d + 1);
    PET::TrialFunction trace(T);
    PET::TestFunction test(T);
    Problem flow(u, pw, pa, U, p, trace, gauge, v, qw, qa, Z, q, test, mean);
    IndexMap<Real> dry, exterior, inactive;
    for (Index i = 0; i < S.getSize(); ++i)
      exterior[i] = 0;
    for (auto c = mesh.getCell(); c; ++c)
    {
      if (c->getAttribute() == Solid)
      {
        for (Index i : S.getDOFs(d, c->getIndex()))
          exterior.erase(i);
        for (Index i : V.getDOFs(d, c->getIndex()))
          dry[i] = 0;
      }
      else
      {
        for (Index i : D.getDOFs(d, c->getIndex()))
          inactive[i] = 0;
      }
    }
    // The common trace has d material components and one tangential jump.
    // Identification applies the transpose to the two virtual works.
    IndexMap<Real> pinned;
    for (Index i = 0; i < T.getSize(); ++i)
      pinned[i] = 0;
    const Math::Vector<Real> up = Math::Vector<Real>::Unit(d, 1);
    const Index translation = T.getDOFs(0, 0)[1];
    FaceNormal n(mesh);
    n.traceOf(Solid);
    MMG::VectorGridFunction direction(V);
    direction = Zero(d);
    for (auto e = mesh.getFace(); e; ++e)
    {
      if (e->getAttribute() != Skin)
        continue;
      const Point x(*e, Polytope::Traits(e->getGeometry()).getCentroid());
      const bool wet =
        cuts || mesh.getConnectivity().getIncidence({1, 2}, e->getIndex()).size() == 2;
      for (Index i : e->getVertices())
      {
        const auto& t = T.getDOFs(0, i);
        const auto& f = V.getDOFs(0, i);
        for (size_t j = 0; j < d; ++j)
        {
          dry.erase(f[j]);
          if (body->tow)
            pinned[t[j]] = j == (cuts ? 1u : 0u) ? (*body->tow + speed[f[j]]) / 2 : 0;
          else if (!body->rigid)
            pinned.erase(t[j]);
        }
        if (wet && body->slip && (!freeSurface || supports(mesh, i, Water)))
        {
          pinned.erase(t[d]);
          const auto normal = e->getMeasure() * n(x);
          direction[f[0]] -= normal.y();
          direction[f[1]] += normal.x();
        }
      }
    }
    const Math::SpatialMatrix<Real> base = Math::SpatialMatrix<Real>::Identity(d, d + 1);
    const MatrixFunction shared(base);
    MatrixFunction slide(d, d + 1, [&](const Point& x) {
      auto P = base;
      const auto t = direction(x);
      if (t.norm() > 0)
      {
        for (size_t j = 0; j < d; ++j)
          P(j, d) = t[j] / t.norm();
      }
      return P;
    });
    DirichletBCBase<Real>::IdentifiedDOFs rows;
    if (body->rigid)
    {
      // Identify every vertical material velocity with one trace unknown.
      // Its test row sums the material inertia, weight and fluid reactions.
      if (body->tow)
        pinned[translation] = *body->tow;
      else
        pinned.erase(translation);
      DirichletBCBase<Real>::IdentifiedDOFs rigid;
      Quadratic verticalMode(S);
      verticalMode = VectorFunction(up);
      for (Index i = 0; i < S.getSize(); ++i)
      {
        if (exterior.count(i))
          continue;
        if (!verticalMode[i])
          exterior[i] = 0;
        else
        {
          auto& [ids, weights] = rigid[i];
          ids.resize(1);
          weights.resize(1);
          ids << translation;
          weights << 1;
        }
      }
      form = form + Fixed(U, Zero(d), rigid, trace);
      for (Index i = 0; i < D.getSize(); ++i)
        inactive[i] = 0;
      for (auto e = mesh.getFace(); e; ++e)
      {
        if (e->getAttribute() != Skin)
          continue;
        for (Index i : e->getVertices())
        {
          const auto& f = V.getDOFs(0, i);
          const Real length = std::hypot(direction[f[0]], direction[f[1]]);
          for (Index a = 0; a < d; ++a)
          {
            auto& [ids, weights] = rows[f[a]];
            ids.resize(2);
            weights.resize(2);
            ids << translation, T.getDOFs(0, i)[d];
            weights << Real(a == 1), (length ? direction[f[a]] / length : 0);
          }
        }
      }
    }
    else
    {
      form = form + DirichletBC(U, shared * trace).on(Skin) +
        DirichletBC(u, slide * trace).on(Skin);
    }
    if (cuts)
    {
      for (const auto& [k, edge] : *cuts)
      {
        if (!edge.skin)
          continue;
        const auto [i, j, r, skin] = edge;
        const auto chord = mesh.getVertexCoordinates(j) - mesh.getVertexCoordinates(i);
        const Index jump = T.getDOFs(0, k)[d];
        if (body->slip && (!freeSurface || supports(mesh, k, Water)))
          pinned.erase(jump);
        for (Index a = 0; a < d; ++a)
        {
          auto& [ids, weights] = rows[V.getDOFs(0, k)[a]];
          if (body->rigid)
          {
            ids.resize(2);
            weights.resize(2);
            ids << translation, jump;
            weights << Real(a == 1), chord[a] / chord.norm();
          }
          else
          {
            ids.resize(3);
            weights.resize(3);
            ids << T.getDOFs(0, i)[a], T.getDOFs(0, j)[a], jump;
            weights << 1 - r, r, chord[a] / chord.norm();
          }
        }
      }
      if (!rows.empty())
        form = form + Fixed(u, Zero(d), rows, trace);
    }
    form = form + Fixed(u, Zero(d), dry) + Fixed(U, Zero(d), exterior) +
      Fixed(trace, Zero(d + 1), pinned) + Fixed(p, Zero(d + 1), inactive);
    // A prescribed material trace leaves the solid pressure constant free.
    if (closed || (body->tow && !body->rigid))
    {
      form =
        form + Integral(gauge, q.x()).over(Solid) + Integral(p.x(), mean).over(Solid);
    }

    const Real G = body->shear, factor = Rubber::variance;
    const auto A = Jacobian(body->position);
    RealFunction mass = [&](const Point& x) {
      return body->material.density * map(x).determinant();
    };
    MatrixFunction metric(d, d, [&](const Point& x) {
      const auto F = map(x).inverse();
      return (F * F.transpose()) * map(x).determinant();
    });
    MatrixFunction stress(d, d, [&](const Point& x) {
      const auto M = A(x);
      // Vertex quadrature corresponds to factor four. A larger value
      // stiffens the within-cell fluctuation. Integrate det F exactly.
      const auto& cell = x.getPolytope();
      const Point center(cell, Polytope::Traits(cell.getGeometry()).getCentroid());
      return (factor * M - (factor - 1) * A(center)) * metric(x) -
        (M.trace() * I - M.transpose());
    });
    VectorFunction loadSolid(d, [&](const Point& x) -> Math::SpatialPoint {
      auto target = body->velocity(x);
      if (body->tow)
      {
        const Index axis = cuts ? 1 : 0;
        target[axis] = (target[axis] + *body->tow) / 2;
        return target / half;
      }
      // For a preloaded float the reference volume work is exactly
      // the weight. Its boundary work is added below.
      if (body->preload)
        return target / half;
      return target / half + g(x);
    });
    auto inertia = Integral(mass * loadSolid, Z);
    inertia.setOrder(4);
    auto force0 = Integral(stress, Jacobian(Z));
    force0.setOrder(2);
    auto center = Integral(Jacobian(U) * metric, Jacobian(Z));
    center.setOrder(1);
    form = form + (1 / half) * Integral(mass * U, Z).over(Solid) - inertia.over(Solid) +
      G * force0.over(Solid) +
      (half * G) *
        Integral(factor * Jacobian(U) * metric + Transpose(Jacobian(U)), Jacobian(Z))
          .over(Solid) -
      ((factor - 1) * half * G) * center.over(Solid) -
      (half * G) * Integral(Div(U), Div(Z)).over(Solid);
    // Initial stress in weak form. Integrate the kink in the reference
    // pressure analytically against the two linear material trace hats.
    VectorFunction traction(d, [&](const Point& x) -> Math::SpatialPoint {
      const auto [level, lid] = *body->preload;
      const auto& edge = x.getPolytope();
      const auto& v = edge.getVertices();
      const auto point = [&](Index i) {
        const auto& dofs = V.getDOFs(0, i);
        return Math::SpatialPoint{labels[dofs[0]], labels[dofs[1]]};
      };
      const auto a = point(v[0]), b = point(v[1]);
      Math::SpatialPoint normal0{b.y() - a.y(), a.x() - b.x()};
      if (normal0.dot(n(x)) < 0)
        normal0 = -normal0;
      const Real t = x.getReferenceCoordinates()[0];
      const Real y = (1 - t) * a.y() + t * b.y();
      Real head = std::max(level - y, 0.);
      const Real l = level - a.y(), r = level - b.y();
      if (l * r < 0)
      {
        const Real h = std::max(l, r), width = h / std::abs(l - r);
        const Real center = l > 0 ? width / 3 : 1 - width / 3;
        head = h * width / 2 * (1 + 12 * (center - 0.5) * (t - 0.5));
      }
      const Real pressure0 =
        gravity * (air.density * (lid - y) + (water.density - air.density) * head);
      return (pressure0 / edge.getMeasure()) * normal0;
    });
    if (body->preload)
    {
      auto boundary = FaceIntegral(traction, Z);
      boundary.setOrder(3);
      form = form - boundary.over(Skin);
    }
    if (body->material.viscosity)
    {
      form = form +
        body->material.viscosity *
          Integral(Jacobian(U) + Transpose(Jacobian(U)), Jacobian(Z)).over(Solid);
    }
    MMG::VectorGridFunction stage(velocity);
    Quadratic solid(body->velocity);
    const auto gradient = Jacobian(stage);
    const auto B = Jacobian(solid);
    // A discontinuous linear pressure tests the three moments of det F.
    VectorFunction basis(d + 1, [](const Point& x) -> Math::SpatialPoint {
      const auto& r = x.getReferenceCoordinates();
      return {1, r.x() - 1. / 3, r.y() - 1. / 3};
    });
    MatrixFunction C(d, d, [&](const Point& x) {
      const auto M = A(x) + half * B(x);
      return M.trace() * I - M.transpose();
    });
    auto pressureForce = Integral(Dot(p, basis) * C, Jacobian(Z));
    auto constraint = Integral(Dot(C, Jacobian(U)), Dot(basis, q));
    pressureForce.setOrder(3);
    constraint.setOrder(3);
    if (!body->rigid)
      form = form - pressureForce.over(Solid) + constraint.over(Solid);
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
      const Real y = x.y(), h = dt * solid(x).y(), b = y + h;
      if (y <= 0 && b <= 0)
        return weight(x) / 2;
      if (y >= 0 && b >= 0)
        return Real(0);
      const Real r = y / h;
      return weight(x) * (b < 0 ? 1 - r * r : r * r) / 2;
    };
    RealFunction force = [&](const Point& x) {
      const Real y = x.y(), h = dt * solid(x).y(), b = y + h;
      if (y * b >= 0)
        return weight(x) * negative(y);
      return weight(x) * (negative(b) * negative(b) - negative(y) * negative(y)) /
        (2 * h) -
        tangent(x) * h;
    };
    // Update the area gradient and the contact set together.
    const size_t limit = cuts ? 50 : 20;
    constexpr Real relative = 1.e-8; // Stage tolerance relative to wave or flow speed.
    for (;;)
    {
      auto system = form;
      if (body->wallStiffness)
      {
        auto contact = FaceIntegral(force, Dot(vertical, Z));
        contact.setOrder(2);
        auto wall = FaceIntegral(tangent * Dot(vertical, U), Dot(vertical, Z));
        wall.setOrder(2);
        system = system + contact.over(Skin) + dt * wall.over(Skin);
      }
      flow = system;
      Solver::KSP(flow).solve();
      ++step.iterations;
      Real change = 0, scale = std::sqrt(G / body->material.density);
      const auto update = [&](auto& field, const auto& solution) {
        for (Index i = 0; i < field.getFiniteElementSpace().getSize(); ++i)
        {
          const Real value = solution[i];
          change = std::max(change, std::abs(value - field[i]));
          scale = std::max(scale, std::abs(value));
          field[i] = value;
        }
      };
      update(stage, u.getSolution());
      update(solid, U.getSolution());
      if (body->rigid || change <= relative * scale)
        break;
      if (step.iterations == limit)
      {
        Alert::Exception() << "Unconverged stage, change " << change / scale
                           << Alert::Raise;
      }
    }

    MMG::VectorGridFunction motion(speed);
    for (auto c = mesh.getCell(); c; ++c)
    {
      if (c->getAttribute() != Solid)
        continue;
      for (Index i : c->getVertices())
      {
        const auto& f = V.getDOFs(0, i);
        for (size_t j = 0; j < d; ++j)
          motion[f[j]] = solid[S.getDOFs(0, i)[j]];
        if (dry.count(f[0]))
          continue;
        const Real x = stage[f[0]] - motion[f[0]], y = stage[f[1]] - motion[f[1]];
        const Real tx = direction[f[0]], ty = direction[f[1]];
        const Real jump = std::hypot(x, y), length = std::hypot(tx, ty);
        step.jump = std::max(step.jump, jump);
        step.interfaceError = std::max(
          step.interfaceError, length ? std::abs(tx * y - ty * x) / length : jump);
      }
    }
    prolong(motion);
    if (cuts)
    {
      // The material solve has replaced the predicted skin velocity. Check
      // the actual motion before committing either field or writing a trace.
      const auto H = Jacobian(motion);
      for (auto cell = mesh.getCell(); cell; ++cell)
      {
        if (cell->getAttribute() == Solid)
          continue;
        const Point x(*cell, Polytope::Traits(cell->getGeometry()).getCentroid());
        if ((I + dt * H(x)).determinant() <= 0)
        {
          step.dt = strainLimit(mesh, H, dt);
          step.retry = true;
          return step;
        }
      }
      for (const auto& [k, edge] : *cuts)
      {
        if (!edge.skin)
          continue;
        const auto t =
          mesh.getVertexCoordinates(edge.j) - mesh.getVertexCoordinates(edge.i);
        const auto& f = V.getDOFs(0, k);
        const Math::SpatialPoint jump{
          stage[f[0]] - motion[f[0]], stage[f[1]] - motion[f[1]]};
        step.jump = std::max(step.jump, jump.norm());
        step.interfaceError = std::max(step.interfaceError,
          body->slip ? std::abs(t.x() * jump.y() - t.y() * jump.x()) / t.norm()
                     : jump.norm());
      }
    }
    if (body->trace)
    {
      // Each block precedes mesh motion. Read the solved field without
      // reopening its PETSc vector for assembly.
      const auto& pressure = std::as_const(pw.getSolution());
      auto& out = *body->trace;
      for (auto e = mesh.getFace(); e; ++e)
      {
        const auto tag = e->getAttribute();
        if (tag != Interface && tag != Contact && tag != Skin)
          continue;
        const auto& star = mesh.getConnectivity().getIncidence({1, 2}, e->getIndex());
        if (std::ranges::none_of(star,
              [&](Index j) { return mesh.getAttribute(2, j) == Water; }))
          continue;
        out << *tag;
        for (Index i : e->getVertices())
        {
          const auto x = mesh.getVertexCoordinates(i);
          const auto& f = V.getDOFs(0, i);
          out << ',' << x.x() << ',' << x.y() << ','
              << pressure[Q.getDOFs(0, i)[0]]
              << ',' << stage[f[0]] << ',' << stage[f[1]];
        }
        out << '\n';
      }
      out << std::endl;
    }
    // Test the constrained normal rows to measure the impulse of the box.
    MMG::VectorGridFunction wall(V);
    wall = Zero(d);
    for (auto face = mesh.getBoundary(); face; ++face)
    {
      const auto tag = face->getAttribute().value();
      if (tag == Wall || tag == Wall + 1)
      {
        for (Index i : face->getVertices())
          wall[V.getDOFs(0, i)[tag - Wall]] = 1;
      }
    }
    const auto wallGradient = Jacobian(wall);
    MMG::RealGridFunction skinTest(Q);
    skinTest = 0.;
    if (cuts && body->tow)
    {
      for (auto face = mesh.getFace(); face; ++face)
      {
        if (face->getAttribute() == Skin || face->getAttribute() == Contact)
        {
          for (Index i : face->getVertices())
            skinTest[i] = 1;
        }
      }
    }
    if (tension > 0 && cuts)
    {
      for (auto e = mesh.getFace(); e; ++e)
      {
        if (e->getAttribute() != Interface)
          continue;
        const auto& rule = QF::QuadratureFormula::get(2, e->getGeometry());
        const auto& points = e->getQuadrature(rule);
        for (size_t j = 0; j < points.getSize(); ++j)
        {
          const auto& x = points.getPoint(j);
          const auto impulse = -dt * tension * rule.getWeight(j) * x.getDistortion() *
            curvature(x);
          step.capillary += impulse;
          for (Index k = 0; k < d; ++k)
            step.wall[k] -= impulse[k] * wall(x)[k];
          step.tensionWork -= dt * tension * rule.getWeight(j) * x.getDistortion() *
            curvature(x).dot(stage(x));
        }
      }
    }
    const auto dy = Grad(skinTest);
    const auto airGradient = Grad(pa.getSolution()),
               waterGradient = Grad(pw.getSolution());
    const auto meshGradient = Jacobian(speed), moveGradient = Jacobian(motion);
    for (auto cell = mesh.getCell(); cell; ++cell)
    {
      const bool rubber = cell->getAttribute() == Solid;
      if ((rubber && !body->material.viscosity) ||
        (freeSurface && cell->getAttribute() == Air))
        continue;
      const auto& rule = QF::QuadratureFormula::get(2, cell->getGeometry());
      const auto& points = cell->getQuadrature(rule);
      for (size_t j = 0; j < points.getSize(); ++j)
      {
        const auto& x = points.getPoint(j);
        const Real w = rule.getWeight(j) * x.getDistortion();
        const auto L = rubber ? B(x) : gradient(x);
        step.viscous +=
          dt * w * material(x).viscosity * (L + L.transpose()).squaredNorm() / 2;
        if (rubber)
          continue;
        const auto uMid = stage(x);
        const auto conv = L * a(x);
        const auto dp = cell->getAttribute() == Air ? airGradient(x) : waterGradient(x);
        const auto rate = (uMid - velocity(x)) / interval + conv;
        const Real dm = w * rho(x);
        const auto residual = rate - g(x) + dp / rho(x);
        const auto subscale = cuts && !cut(x) ? tau(x) * residual : half * conv;
        if (!cuts)
          step.drag += dm * rate.x();
        if (cuts)
        {
          const auto H = wallGradient(x);
          const Real pressureValue =
            cell->getAttribute() == Air ? pa.getSolution()(x) : pw.getSolution()(x);
          step.convection -= dt * dm * conv;
          step.sweep += dm * ((I + dt * moveGradient(x)).determinant() - 1) * uMid;
          for (Index k = 0; k < d; ++k)
          {
            step.wall[k] += dt *
              (dm * ((rate[k] - acceleration[k]) * wall(x)[k] +
                       subscale[k] * H.row(k).dot(a(x))) +
                w * (material(x).viscosity * (L + L.transpose()).row(k).dot(H.row(k)) -
                      pressureValue * H(k, k)));
          }
          step.gravityWork -= dt * gravity * dm * uMid.y();
          step.transient += dm * (uMid - velocity(x)).squaredNorm() / 2;
          if (body->tow)
          {
            const auto dv = dy(x);
            const auto shear = (L + L.transpose()) * dv;
            step.drag -= dm * (rate.x() * skinTest(x) + subscale.x() * dv.dot(a(x))) +
              w * (material(x).viscosity * shear.x() - pressureValue * dv.x());
            step.lift -=
              dm * ((rate.y() + gravity) * skinTest(x) + subscale.y() * dv.dot(a(x))) +
              w * (material(x).viscosity * shear.y() - pressureValue * dv.y());
          }
        }
        step.fluidPressure += dt * w * tau(x) * dp.dot(residual);
        step.transport += dt * dm *
          (body->wallStiffness && cell->getAttribute() == Air
              ? meshGradient(x).trace() * uMid.squaredNorm() / 2
              : uMid.dot(conv));
        step.streamline += dm * dt * conv.dot(subscale);
        step.dilation += dm * (cuts ? uMid : 2 * uMid - velocity(x)).squaredNorm() *
          ((I + dt * moveGradient(x)).determinant() - 1) / 2;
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
          const Real h = dt * solid(x).y(), b = negative(x.y() + h);
          step.contactEnergy += w * weight(x) * b * b / 2;
          step.contactWork += w * (force(x) + tangent(x) * h) * h;
        }
      }
    }
    for (Index i = 0; i < V.getSize(); ++i)
      velocity[i] += (stage[i] - velocity[i]) / theta;
    for (Index i = 0; i < S.getSize(); ++i)
    {
      body->position[i] += dt * solid[i];
      body->velocity[i] = 2 * solid[i] - body->velocity[i];
    }
    mesh.displace(dt * motion);
    return step;
  }
}
