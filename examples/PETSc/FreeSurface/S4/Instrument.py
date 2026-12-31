# Distributed under the Boost Software License, Version 1.0.
"""Instrument a private build copy only. Never edit the original S2 headers."""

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


edit("L1/Water.h", "grid(0, 2.4, h, growth, patch)", "grid(0, chart, h, growth, patch)")
edit(
    "S2/Power.h",
    "return 2 * load;",
    """observe(s.m_nodes, s.m_skin, s.m_rows,
          s.m_ports, s.m_pressure, s.m_dt, start);
        return 2 * load;""",
)
(directory / "S2/PowerEntry.cpp").write_text((directory / "S4/Loads.cpp").read_text())
if os.getenv("WAKE"):
    edit("L1/Water.h", '#include "Line.h"', '#include "Line.h"\n#include "../S4/Wake.h"')
    edit(
        "L1/Water.h",
        "m_nodes.resize(count);",
        """m_nodes.resize(count);
      distanceToAxis.resize(count);""",
    )
    edit(
        "L1/Water.h",
        "const Real volume = w.prod()",
        """distanceToAxis[i] = std::hypot(q.x(), q.y()) * f;
        const Real volume = w.prod()""",
    )
    edit("S2/PowerEntry.cpp", "time += dt;", "time += dt;\n    wake(time, nodes);")
