"""Check flat contacts beyond the 315 forward cap at three native radii."""

import json
import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
columns = import_module("278-columns")
cap = F(50063, 8192)

if __name__ == "__main__":
    columns.w.wall.verify_constants()
    source = json.loads(Path(__file__).with_suffix(".json").read_text())
    assert [(F(r["a"]), columns.old.CAP + F(r["gap"])) for r in source] == [
        (F(921, 400), cap + F(5, 8192)),
        (F(2303, 1000), cap + F(1, 512)),
        (F(461, 200), cap + F(1, 128)),
    ]
    for row in source:
        assert len(row["free"]) == 15
        columns.check(row)
