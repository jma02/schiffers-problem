"""Verify the rear portion of the 2.28 contact comparison, including its curvature knots."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
curve = import_module("280-rear-curve")
old = import_module("274-left-center")
wall = old.shifted
bank = json.loads((here/"280-rear-rows.json").read_text())
RADIUS = F(57,25)


def verify(piece):
    i = piece[0]
    assert 0 <= i <= 51
    with patch.object(wall, "graph", curve.graph):
        if str(i) not in bank:
            with patch.object(old, "RADIUS", RADIUS):
                return old.verify(piece)
        rows = [[v/8 for v in row] for row in bank[str(i)]]
        with (
            patch.dict(wall.BANK, {str(i): rows}),
            patch.object(wall, "RADIUS", RADIUS),
            patch.object(wall.forward, "adaptive_cell", old.check_trained),
        ):
            return wall.verify(piece)


def pieces(panels):
    for i in panels:
        n = 4 if 17 <= i <= 28 else 1
        for j in range(n):
            yield i, j, n


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panels", type=int, nargs="+", default=range(52))
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    curve.geometry()
    failures = 0
    with ProcessPoolExecutor(args.jobs) as pool:
        tasks = {pool.submit(verify, job):job for job in pieces(args.panels)}
        for future in as_completed(tasks):
            try:
                print(*future.result(), sep="\t", flush=True)
            except RuntimeError as exc:
                failures += 1
                print("Unresolved", *tasks[future], repr(exc), sep="\t", flush=True)
    if failures:
        sys.exit(f"{failures} unresolved pieces")
