/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "../S1/Material.h"
#include <iomanip>
#include <iostream>

namespace FreeSurface
{
  /**
   * @brief Apply S3 material trials and constrained film impulses.
   *
   * The driver supplies the undeformed half-ball mesh, scaled time step
   * and loads on the skin. Centre translation is solved separately.
   */
  void step()
  {
    Real speed;
    if (!(std::cin >> speed) || !(speed > 0))
      Alert::Exception() << "Missing speed." << Alert::Raise;
    Material solid(speed, false);
    std::vector<Index> skin;
    for (const auto& face : solid.faces)
    {
      for (Index i : face)
        skin.push_back(i);
    }
    std::sort(skin.begin(), skin.end());
    skin.erase(std::unique(skin.begin(), skin.end()), skin.end());
    std::cout << std::setprecision(17) << skin.size() << ' ' << solid.faces.size() << ' '
              << solid.mass.sum() << '\n';
    for (Index i : skin)
      std::cout << i << ' ' << solid.x.col(i).transpose() << '\n';
    for (const auto& f : solid.faces)
      std::cout << f[0] << ' ' << f[1] << ' ' << f[2] << '\n';
    solid.record(true, std::cout);
    std::cout << std::endl;
    const auto write = [&](const Field& data) {
      for (Index i : skin)
        std::cout << data.col(i).transpose() << '\n';
      std::cout.flush();
    };
    const auto read = [&]() {
      Field load = Field::Zero(3, solid.x.cols());
      for (Index i : skin)
      {
        if (!(std::cin >> load(0, i) >> load(1, i) >> load(2, i)))
          Alert::Exception() << "Missing skin load." << Alert::Raise;
      }
      for (Index d : {0, 2})
        load.row(d) -= (load.row(d).sum() / solid.mass.sum()) * solid.mass.transpose();
      return load;
    };
    std::string action;
    Field last;
    Real dt = 0;
    while (std::cin >> action)
    {
      if (action == "trial")
      {
        if (!(std::cin >> dt) || !(dt > 0))
          Alert::Exception() << "Invalid step." << Alert::Raise;
        last = read();
        solid.trial(last, dt);
        write(solid.y);
      }
      else if (action == "accept" && dt > 0)
      {
        solid.accept(last, dt);
        dt = 0;
        solid.project();
        write(solid.v);
      }
      else if (action == "response")
      {
        write(solid.response(read()));
      }
      else if (action == "film")
      {
        solid.kick(read());
        write(solid.v);
        solid.record(false, std::cout);
        std::cout << std::endl;
      }
      else
        Alert::Exception() << "Unknown material operation." << Alert::Raise;
    }
  }
}

int main()
{
  try
  {
    FreeSurface::step();
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return 1;
  }
}
