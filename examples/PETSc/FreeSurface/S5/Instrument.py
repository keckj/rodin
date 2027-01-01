# Distributed under the Boost Software License, Version 1.0.
"""Add S5 output only in the private build tree, as in S4."""
import os
from pathlib import Path

directory = Path(__file__).resolve().parent.parent
if not directory.is_relative_to(Path(os.environ["Q1"]) / "src"):
    raise ValueError("instrumentation requires node scratch")


def edit(path, before, after):
    file = directory / path
    text = file.read_text()
    if text.count(before) != 1:
        raise ValueError(path)
    file.write_text(text.replace(before, after))


edit("L1/Water.h", "grid(0, 2.4, h, growth, patch)",
     'grid(0, std::stod(std::getenv("S5_CHART")), h, growth, patch)')
edit("S2/Power.h", '#include "../L1/Water.h"', '#include "../S5/Sectors.h"')
edit("S2/Power.h", "return 2 * load;",
     """sectors(s.m_nodes, s.m_skin, s.m_ports, s.m_pressure, s.m_dt);
        return 2 * load;""")
