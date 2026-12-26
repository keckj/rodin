/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

/**
 * @example PETSc/FreeSurface/Immersed.cpp
 * @brief Pressure impulse of a sphere in water, initially at rest.
 *
 * Arguments are unit ball and exterior MEDIT meshes and target spacing
 * at the ball in radii. The matching box has half-side eight radii.
 */
#include <iomanip>
#include <numbers>
#include <Rodin/Solver.h>
#include "Reconstruction.h"

namespace FreeSurface
{
  /// Remesh @p water around @p ball at spacing @p h and impose a unit speed increment.
  void impulse(MMG::Mesh& ball, MMG::Mesh& water, Real h)
  {
    constexpr Real box = 8;
    constexpr Real eps = 64 * std::numeric_limits<Real>::epsilon();
    ball.getConnectivity().compute(2, 3);
    water.getConnectivity().compute(2, 3).compute(1, 3).compute(2, 1);
    // Identify each original skin triangle on the external mesh, including
    // all coordinate bits. Required vertices alone would allow edge flips.
    for (auto f = ball.getBoundary(); f; ++f)
    {
      ball.setAttribute(f.key(), Skin);
      ball.setRequiredTriangle(f->getIndex());
      for (Index i : f->getVertices())
        ball.setRequiredVertex(i);
    }
    const auto verify = [&](const MMG::Mesh& mesh, const IndexMap<Index>& image) {
      for (const auto& [i, j] : image)
      {
        const auto x = ball.getVertexCoordinates(i), y = mesh.getVertexCoordinates(j);
        if (std::memcmp(x.getData().data(), y.getData().data(), 3 * sizeof(Real)))
          Alert::Exception() << "Skin coordinates differ." << Alert::Raise;
      }
      size_t count = 0;
      for (auto f = mesh.getBoundary(); f; ++f)
      {
        if (f->getAttribute() == Skin)
          ++count;
      }
      if (count != ball.getRequiredTriangles().size())
        Alert::Exception() << "Skin is not the entire inner boundary." << Alert::Raise;
    };
    verify(water, Reconstruction::pin(ball, water));
    for (auto face = water.getBoundary(); face; ++face)
    {
      if (face->getAttribute() == Skin)
        continue;
      water.setAttribute(face.key(), Outlet);
      for (Index i : face->getVertices())
      {
        const auto x = water.getVertexCoordinates(i);
        size_t axes = 0;
        for (Index j = 0; j < 3; ++j)
          axes += std::abs(std::abs(x[j]) - box) < eps * box;
        if (!axes)
          Alert::Exception() << "Unexpected exterior vertex." << Alert::Raise;
        if (axes == 3)
          water.getCorners().insert(i);
      }
    }
    for (auto edge = water.getPolytope(1); edge; ++edge)
    {
      const auto& ids = edge->getVertices();
      const auto x = water.getVertexCoordinates(ids[0]),
                 y = water.getVertexCoordinates(ids[1]);
      size_t axes = 0;
      for (Index j = 0; j < 3; ++j)
        axes += std::abs(std::abs(x[j] + y[j]) - 2 * box) < 2 * eps * box;
      if (axes == 2)
      {
        water.setAttribute(edge.key(), Wall);
        water.setRidge(edge->getIndex());
      }
    }
    auto fitted = water;
    {
      P1 V(fitted);
      MMG::RealGridFunction size(V);
      for (Index i = 0; i < fitted.getVertexCount(); ++i)
      {
        // Grade the dipole far field, with a cap at a quarter of the half-side.
        const Real r = fitted.getVertexCoordinates(i).norm();
        size[V.getDOFs(0, i)[0]] = std::min(box / 4, h * r);
      }
      MMG::Adapt()
        .setHMin(h / 3)
        .setHMax(box / 4)
        .setHausdorff(h / 40)
        .setAngleDetection(false)
        .adapt(fitted, size);
    }
    fitted.getConnectivity().compute(2, 3);
    // Count round-off repairs separately from the required-face check.
    size_t repaired = 0;
    {
      Location::AABB lookup(fitted);
      for (Index i : ball.getRequiredVertices())
      {
        const auto x = ball.getVertexCoordinates(i);
        const auto p = lookup.locate(0, x);
        if (!p)
          Alert::Exception() << "Missing material vertex." << Alert::Raise;
        const auto y = fitted.getVertexCoordinates(p->getPolytope().getIndex());
        repaired +=
          std::memcmp(x.getData().data(), y.getData().data(), 3 * sizeof(Real)) != 0;
      }
    }
    verify(fitted, Reconstruction::pin(ball, fitted));
    const auto measures = quality(fitted);
    P1 Q(fitted);
    TrialFunction phi(Q);
    TestFunction v(Q);
    Problem laplace(phi, v);
    const BoundaryNormal normal(fitted);
    RealFunction flux = [&](const Point& x) { return normal(x)[2]; };
    laplace = Integral(Grad(phi), Grad(v)) - BoundaryIntegral(flux, v).over(Skin) +
      DirichletBC(phi, Zero()).on(Outlet);
    Solver::CG solver(laplace);
    constexpr Real tolerance = 1.e-11; // Relative tolerance for the pressure impulse.
    solver.setTolerance(tolerance).solve();
    if (!solver.success())
      Alert::Exception() << "Pressure impulse did not converge." << Alert::Raise;
    Real work = 0, energy = 0;
    const auto gradient = Grad(phi.getSolution());
    for (auto c = fitted.getCell(); c; ++c)
    {
      const Point x(*c, Polytope::Traits(c->getGeometry()).getCentroid());
      energy += c->getMeasure() * gradient(x).squaredNorm();
    }
    for (auto f = fitted.getBoundary(); f; ++f)
    {
      if (f->getAttribute() != Skin)
        continue;
      const Point x(*f, Polytope::Traits(f->getGeometry()).getCentroid());
      work += f->getMeasure() * flux(x) * phi.getSolution()(x);
    }
    std::cout << std::setprecision(16) << "skin " << ball.getRequiredVertices().size()
              << " faces " << ball.getRequiredTriangles().size() << " repaired "
              << repaired << " cells " << water.getCellCount() << " -> "
              << fitted.getCellCount() << " qmin " << measures.first() << " det "
              << measures.second() << " volume " << ball.getMeasure(3) << " box "
              << fitted.getMeasure(3) + ball.getMeasure(3) << " work " << work
              << " energy " << energy << " mass/V " << work / ball.getMeasure(3)
              << " mass/sphere " << work / (4 * std::numbers::pi_v<Real> / 3)
              << std::endl;
    fitted.save("water.mesh", IO::FileFormat::MEDIT);
  }
}

int main(int argc, char** argv)
{
  using namespace Rodin;
  try
  {
    if (argc != 4)
      Alert::Exception() << "Expected ball, exterior and spacing." << Alert::Raise;
    MMG::Mesh ball, water;
    ball.load(argv[1], IO::FileFormat::MEDIT);
    water.load(argv[2], IO::FileFormat::MEDIT);
    FreeSurface::impulse(ball, water, std::stod(argv[3]));
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return EXIT_FAILURE;
  }
}
