# Distributed under the Boost Software License, Version 1.0.
"""Insert the same raw checkpoint at every accepted step of either control build."""
from pathlib import Path
import sys

file = Path(sys.argv[1])
s = file.read_text()
needle = "          out << k << ',' << time * 1.e-6"
assert s.count(needle) == 1
dump = r"""          static std::ofstream bits("states.bin", std::ios::binary);
          const auto save = [&](const Real* a, Index n) {
            bits.write(reinterpret_cast<const char*>(a), n * sizeof(Real));
          };
          save(&time, 1);
          save(&origin, 1);
          save(X.data(), 3);
          save(U.data(), 3);
          save(&omega, 1);
          save(impulse.data(), 3);
          save(drag.data(), 3);
          save(&normal, 1);
          for (const Vec& point : pool.x)
            save(point.data(), 3);
          save(pool.velocity.data(), pool.velocity.size());
          save(pool.mass.data(), pool.mass.size());
          if (!bits)
            Alert::Exception() << "Checkpoint write failed." << Alert::Raise;
"""
file.write_text(s.replace(needle, dump+needle))
