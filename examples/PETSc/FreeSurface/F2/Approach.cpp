/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "../S2/Power.h"
#include <Kokkos_Core.hpp>

/**
 * @brief Drive the original S2 sphere from positive clearance into still water.
 *
 * The gap is in radii. Remaining arguments use the L1 input format for
 * prescribed motion. The speed sets units only for the vent law.
 */
int main(int argc, char** argv)
{
  Kokkos::ScopeGuard guard(argc, argv);
  try
  {
    Rodin::Real gap, speed;
    if (!(std::cin >> gap >> speed))
      return 2;
    Entry::Power study("translate", "vent", "both", "dual", speed);
    Entry::Water water;
    std::ofstream out("trace.csv");
    water.run(std::cin, out, nullptr, gap, &study);
  }
  catch (const std::exception& e)
  {
    std::cerr << e.what() << std::endl;
    return 1;
  }
}
