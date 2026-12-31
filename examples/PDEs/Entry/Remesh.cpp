/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */
#include <iomanip>
#include <numbers>
#include <Rodin/Geometry.h>
#include <Rodin/MMG.h>

using namespace Rodin;
using namespace Rodin::Geometry;
using namespace Rodin::Variational;

int main()
{
  // Unit interval along a wall at r=1. Each test has a known radial measure.
  constexpr Real pi = std::numbers::pi;
  std::cout << std::setprecision(16);
  for (size_t n : { 25, 50, 100, 200 })
  {
    for (Real width : { 0.125, 0.0025 })
    {
      for (bool curved : { false, true })
      {
        MMG::Mesh mesh;
        mesh = mesh.UniformGrid(Polytope::Type::Triangle, { n + 1, n + 1 });
        mesh.scale(1.0 / n);
        for (auto c = mesh.getCell(); c; ++c)
          mesh.setAttribute(c.key(), 1);
        P1 space(mesh);
        MMG::RealGridFunction level(space);
        level = [&](const Point& p) {
          return p.x() - width * (curved ? 1 + p.y() * p.y() : 1);
        };
        // Integral of pi (2w+w^2) for w=a or a(1+z^2).
        const Real exact = pi * (2 * width * (curved ? 4. / 3 : 1.) +
                                 width * width * (curved ? 28. / 15 : 1.));
        std::cout << "start " << n << " " << width << " " << curved << std::endl;
        try
        {
          auto fitted = MMG::LevelSetDiscretizer()
                          .split(1, { 1, 2 })
                          .setBoundaryReference(3)
                          .setHMax(1. / n)
                          .setAngleDetection(false)
                          .discretize(level);
          Real volume = 0, energy = 0;
          P1 vh(fitted);
          GridFunction speed(vh);
          speed = [](const Point&) { return Real(1); };
          for (auto c = fitted.getCell(); c; ++c)
          {
            if (c->getAttribute() != 1)
              continue;
            Point x(*c, Polytope::Traits(c->getGeometry()).getCentroid());
            const Real dv = 2 * pi * (1 + x.x()) * c->getMeasure();
            volume += dv;
            energy += 0.5 * dv * speed(x) * speed(x);
          }
          std::cout << "layer " << n << " " << width << " " << curved << " " << exact
                    << " " << volume << " " << energy << " " << volume - exact << std::endl;
        }
        catch (const std::exception& e)
        {
          std::cout << "failure " << e.what() << std::endl;
        }
      }
    }
  }
}
