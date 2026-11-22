"""Repeat the matched endpoint experiment on an exact square-root end."""

import cmath
import importlib.util
from pathlib import Path

directory = Path(__file__).resolve().parent
source = directory / "hard_matched_end_check.py"
if not source.is_file():
    source = directory.parent / "continuation" / source.name
spec = importlib.util.spec_from_file_location("matched_end", source)
solver = importlib.util.module_from_spec(spec)
spec.loader.exec_module(solver)


def square_root_end(t):
    # The finite branch values are exactly 0 and 1/2.
    q = 0.25
    w = t - q
    root = w * cmath.sqrt(1 - (q / w) ** 2)
    return q + (w + root) / 2, (1 + w / root) / 2


if __name__ == "__main__":
    solver.mapping = square_root_end
    for k in (0.04, 0.01, 0.0025):
        solver.run(k)
