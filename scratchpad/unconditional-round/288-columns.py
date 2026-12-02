"""Check explicit flat axial jets at the two reporting radii."""

import json
import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
columns = import_module("278-columns")

if __name__ == "__main__":
    columns.w.wall.verify_constants()
    rows = json.loads(Path(__file__).with_suffix(".json").read_text())
    assert [(F(r["a"]), F(r["gap"])) for r in rows] == [
        (F(459, 200), F(5, 16)),
        (F(459, 200), F(83, 256)),
        (F(23, 10), F(3, 8)),
        (F(23, 10), F(97, 256)),
    ]
    for row in rows:
        columns.check(row)
