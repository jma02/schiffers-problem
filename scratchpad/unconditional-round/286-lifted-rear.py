"""Certify the raised 280 rear wall on panels 18 through 22 at 2.285."""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import cache, partial
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
rear = import_module("280-rear-roof")
base_graph = rear.curve.graph
original = rear.old.left.original_check
charts = rear.wall.rear.front.projective
original_charts = charts.projective
rows = json.loads((directory / "286-rear-rows.json").read_text())
RADIUS = F(457, 200)


@cache
def graph(height, x):
    y, slope, curvature = base_graph(x)
    return y + height, slope, curvature


def above(piece, height):
    with (
        patch.object(rear, "RADIUS", RADIUS),
        patch.object(rear.curve, "graph", partial(graph, height)),
    ):
        return rear.verify(piece)


def verify(task):
    i, part, parts, denominator = task
    assert 18 <= i <= 22 and 0 <= part < parts and denominator in (64, 128)
    height = F(1, denominator)
    if str(i) not in rows:
        return above((i, part, parts), height)
    extra = list(dict.fromkeys(tuple(r) for r in rear.bank[str(i)] + rows[str(i)]))

    def choose(cell, ratios):
        return original(cell, ratios=(0.004, 0.00012, 0.03125, 0.125, 0.000005, 1e-9))

    def deeper(mats, depth):
        return original_charts(mats, depth=max(10, depth))

    with (
        patch.dict(rear.bank, {str(i): extra}),
        patch.object(rear.old.left, "original_check", choose),
        patch.object(charts, "projective", deeper),
    ):
        return above((i, part, parts), height)


def audit():
    rear.wall.guard.configure()
    cuts = rear.wall.shifted_cuts()
    expected = {(F(1, 128), i, j, 4) for i in range(18, 23) for j in range(4)}
    expected.add((F(1, 64), 21, 3, 4))
    seen = set()
    totals = [0, 0, 0]
    with (directory / "286-rear-replay.tsv").open() as file:
        for row in csv.DictReader(file, delimiter="\t"):
            height = F(row["lift"])
            i, j, n = (int(row[k]) for k in ("panel", "part", "parts"))
            key = height, i, j, n
            assert key in expected and key not in seen
            seen.add(key)
            l, r = cuts[i : i + 2]
            xl, xr = [l + (r - l) * t / n for t in (j, j + 1)]
            assert (xl, xr) == (F(row["x_lower"]), F(row["x_upper"]))
            floor = min(graph(height, x)[0] for x in (xl, xr))
            upper = min(
                max((rear.wall.WIDE * c - u * x) / v for x in (xl, xr))
                for u, v, c in rear.wall.guard.ORIGINAL_ROWS()
                if v > 0
            )
            assert F(row["max_offset"]) == F(((upper - floor) * 1024).__ceil__(), 1024)
            counts = [int(row[k]) for k in ("spatial", "curvature", "projective")]
            assert all(v > 0 for v in counts)
            if height == F(1, 128):
                totals = [a + b for a, b in zip(totals, counts, strict=True)]
    assert seen == expected
    print(
        "Verified 20 lower-lift pieces and the higher-lift endpoint quarter:", *totals
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panels", nargs="+", type=int, default=range(18, 23))
    p.add_argument("--part", type=int)
    p.add_argument("--parts", type=int, default=4)
    p.add_argument("--denominator", type=int, default=128, choices=(64, 128))
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--audit", action="store_true")
    a = p.parse_args()
    rear.curve.geometry()
    if a.audit:
        audit()
        sys.exit(0)
    tasks = [
        (i, j, a.parts, a.denominator)
        for i in a.panels
        for j in range(a.parts)
        if a.part is None or j == a.part
    ]
    assert tasks
    with ProcessPoolExecutor(a.jobs) as pool:
        for f in as_completed([pool.submit(verify, task) for task in tasks]):
            print(*f.result(), sep="\t", flush=True)
