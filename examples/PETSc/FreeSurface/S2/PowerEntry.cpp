/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "../S1/Shell.h"
#include <Kokkos_Core.hpp>
#include <memory>

namespace Entry
{
  /// Prescribed affine, isochoric deformation centred on the moving origin.
  class Spheroid final : public Boundary
  {
    std::unique_ptr<Shell> mesh;
    Real time = 0;

    static Vec axes(Real t)
    {
      const Real stretch = 1 + .08 * (1 - std::cos(2 * pi * t));
      return Vec(1 / std::sqrt(stretch), 1 / std::sqrt(stretch), stretch);
    }

    public:
      void attach(const std::array<Line, 3>& factors) override
      {
        mesh = std::make_unique<Shell>(factors);
        capacity.resize(mesh->initial().size());
        swept.resize(capacity.size());
        impulse.resize(mesh->plane());
        speed.resize(mesh->plane());
      }

      void begin(std::vector<Node>& nodes, std::vector<Row>& rows,
        std::vector<Edge>& edges, std::vector<Port>& ports, Real dt) override
      {
        mesh->metrics(nodes, rows, edges, ports);
        const Vec a = axes(time);
        time += dt;
        const Vec b = axes(time);
        std::vector<Real> radii;
        for (const Vec& ray : mesh->rays)
          radii.push_back(1 / ray.cwiseQuotient(b).norm());
        mesh->trial(radii, dt, capacity, swept);
        for (Index i = 0; i < speed.size(); ++i)
        {
          const Vec label = mesh->directions[i].cwiseQuotient(a).normalized();
          speed[i] = label.cwiseProduct(b - a) / dt;
        }
      }

      bool update() override
      {
        mesh->commit();
        return true;
      }

      bool split() const override
      {
        return false;
      }

      void film(std::vector<Node>&, const std::vector<Real>&, Real, Vec&) override
      {
        Alert::Exception() << "Prescribed boundary does not recoil." << Alert::Raise;
      }

      void record(bool, std::ostream&) const override {}
  };
}

#include "Power.h"

using namespace Rodin;

int main(int argc, char** argv)
{
  Kokkos::ScopeGuard guard(argc, argv);
  try
  {
    std::string mode, law, stage, method;
    Real speed;
    if (!(std::cin >> mode >> law >> stage >> method >> speed))
      return 2;
    Entry::Power study(mode, law, stage, method, speed);
    Entry::Spheroid wall;
    const Real gap = (mode == "withdraw" || mode == "prewet") ? -.4
      : mode == "oscillate" || mode == "stretch"              ? -.25
                                                              : 0;
    std::ofstream out("trace.csv");
    Entry::Water water;
    water.run(std::cin, out, mode == "stretch" ? &wall : nullptr, gap, &study);
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return 1;
  }
}
