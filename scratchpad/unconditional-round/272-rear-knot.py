"""Verify the full unmodified shifted rear knot at 2.27 using no added area."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
earlier = import_module("268-shifted-left")
A = F(227, 100)
KNOT = json.loads(Path(__file__).with_name("272-knot-rows.json").read_text())


def verify(piece):
    base = earlier.EXTRA
    rows = {"21": base["21"] + KNOT, "22": base["21"] + base["19"] + KNOT}
    with patch.object(earlier.shifted, "RADIUS", A), patch.dict(earlier.EXTRA, rows):
        return earlier.verify(piece)


def pieces():
    for i in range(18, 23):
        n = 4 if i in (21, 22) else 1
        for j in range(n):
            yield i, j, n


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--panel", type=int)
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    tasks = [t for t in pieces() if args.panel is None or t[0] == args.panel]
    if not tasks:
        p.error("No certified piece for this panel")
    with ProcessPoolExecutor(args.jobs) as pool:
        for row in pool.map(verify, tasks):
            print(*row, sep="\t", flush=True)
