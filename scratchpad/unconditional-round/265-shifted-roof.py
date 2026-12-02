"""Test a horizontal shift of the comparison curve at native radius 2.26."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import partial
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
forward = import_module("260-forward-zero")
rear = forward.rear
guard = rear.guard
RADIUS = F(113, 50)
SHIFT = F(1, 8)
WIDE = F(69, 64)
BANK = json.loads(Path(__file__).with_name("265-shifted-rows.json").read_text())
native_cuts = guard.graph_region


def graph(x):
    return guard.previous.curve(x - SHIFT, guard.previous.TIP)


def shifted_cuts():
    original = native_cuts()
    left, right = original[0], original[-1] + SHIFT
    nodes = {left, right, *(v + SHIFT for v in [*original, *guard.roof.NODES])}
    return sorted(v for v in nodes if left <= v <= right)


def verify(piece):
    index, part, parts = piece
    guard.configure()
    cuts = shifted_cuts()
    l, r = cuts[index : index + 2]
    y, slope, second = graph((l + r) / 2)
    assert second <= 0
    for endpoint in (l, r):
        t = endpoint - (l + r) / 2
        assert graph(endpoint)[:2] == (y + slope * t + second * t**2 / 2, slope + second * t)
    # Every possible break in the translated physical curve is a panel edge.
    knots = {*guard.roof.NODES, guard.previous.TIP, F(19, 4), F(43, 8), guard.previous.RIGHT}
    assert not any(l < x + SHIFT < r for x in knots)
    rows = BANK[str(index)]
    evaluate = partial(forward.adaptive_cell, ratios=(2**-13, 2**-9, 2**-6, 2**-3))
    with (
        patch.multiple(rear, A=RADIUS, OFFSET=F(0), ROWS=rows, check_cell=evaluate),
        patch.object(guard, "graph_region", shifted_cuts),
        patch.object(rear.pair.spline, "graph", graph),
    ):
        rear.energy_rows.cache_clear()
        rear.pair.corners.cache_clear()
        rear.pair.location.cache_clear()
        return rear.run(index, part, parts, widen=WIDE)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, epilog="For the complete proof run 265-native-replay.py.")
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--panels", type=int, nargs="+", required=True)
    p.add_argument("--parts", type=int, default=1)
    args = p.parse_args()
    guard.configure()
    todo = args.panels
    bad = 0
    with ProcessPoolExecutor(args.jobs) as pool:
        tasks = {pool.submit(verify, (i, j, args.parts)): (i, j) for i in todo for j in range(args.parts)}
        for f in as_completed(tasks):
            try:
                print(*f.result(), sep="\t", flush=True)
            except (RuntimeError, AssertionError) as exc:
                print("Unresolved", *tasks[f], repr(exc), sep="\t", flush=True)
                bad += 1
    if bad:
        sys.exit(f"{bad} unresolved pieces")
