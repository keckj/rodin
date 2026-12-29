/*
 * Distributed under the Boost Software License, Version 1.0.
 * (See accompanying file LICENSE or copy at https://www.boost.org/LICENSE_1_0.txt)
 */

#include "Water.h"
#include <Kokkos_Core.hpp>

int main(int argc, char** argv)
{
  Kokkos::ScopeGuard guard(argc, argv);
  using Host = Kokkos::DefaultHostExecutionSpace;
  std::vector<std::string> jobs;
  std::string line;
  while (std::getline(std::cin, line))
    jobs.push_back(line);
  Host().print_configuration(std::cout);
  Kokkos::parallel_for("Independent water entries",
    Kokkos::RangePolicy<Host>(0, jobs.size()), [&](size_t i) {
      std::istringstream input(jobs[i]);
      std::string path;
      input >> path;
      std::ofstream output(path + ".csv"), status(path + ".status");
      auto start = std::chrono::steady_clock::now();
      try
      {
        Entry::Water().run(input, output);
        status << "done";
      }
      catch (const std::exception& e)
      {
        status << "failed " << e.what();
      }
      status
        << " seconds="
        << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
        << std::endl;
    });
}
