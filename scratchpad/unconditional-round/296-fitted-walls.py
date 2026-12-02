"""Verify supporting contacts on the fixed radius-2.30 comparison."""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import cache, partial
from importlib import import_module
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
curve = import_module("296-fitted-curve")
reference = import_module("287-fitted-walls")
ROWS = json.loads((directory / "296-fitted-rows.json").read_text())
pair = curve.wall.rear.pair
historical_graph = pair.spline.graph
initialize = pair.setup.__wrapped__

REPLAY = directory / "296-fitted-replay.tsv"
BANK_FILES = {
    "rear": "298-rear-rows.json",
    "high": "298-fringe-rows.json",
    "center": "296-center-rows.json",
    "tail": "296-center-rows.json",
}


@cache
def initialize_energy():
    # The arithmetic initializer also rebuilds the 237 mesh and validates its endpoints.
    # Scope that calculation to its own graph. The wall readings use the 296 graph.
    with patch.object(pair.spline, "graph", historical_graph):
        initialize()
    assert pair.A == curve.RADIUS and pair.spline.graph is curve.graph


@cache
def extra_rows(method):
    return json.loads((directory / BANK_FILES[method]).read_text())


def verify(piece, method="fitted"):
    if method == "tail":
        return import_module("301-forward-tail").verify(piece)
    rows = ROWS if method == "fitted" else extra_rows(method)
    rear = curve.wall.rear
    runner = partial(rear.run, max_depth=23) if method == "center" else rear.run
    with (
        patch.multiple(reference, curve=curve, ROWS=rows),
        patch.object(pair, "setup", initialize_energy),
        patch.object(rear, "run", runner),
    ):
        return reference.verify(piece, "fitted")


def manifest():
    grid = curve.cuts()
    records = []
    with REPLAY.open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            i, j, n = (int(row[k]) for k in ("panel", "part", "parts"))
            assert 0 <= i < 108 and 0 <= j < n
            left, right = grid[i : i + 2]
            x, z = (left + (right - left) * t / n for t in (j, j + 1))
            assert (x, z) == (F(row["x_lower"]), F(row["x_upper"]))
            lower = min(curve.graph(t)[0] for t in (x, z))
            cap = min(
                max((curve.wall.WIDE * h - u * t) / v for t in (x, z))
                for u, v, h in curve.wall.guard.ORIGINAL_ROWS()
                if v > 0
            )
            top = F(((cap - lower) * 1024).__ceil__(), 1024)
            assert top == F(row["max_offset"])
            counts = tuple(int(row[k]) for k in ("spatial", "curvature", "projective"))
            assert all(q > 0 for q in counts)
            method = row["method"]
            assert method == "fitted" or method in BANK_FILES
            assert str(i) in (ROWS if method == "fitted" else extra_rows(method))
            records.append(((i, j, n), method, (x, z, top, *counts)))
    assert {r[0][0] for r in records} == set(range(108))
    assert records[0][2][0] == grid[0] and records[-1][2][1] == grid[-1]
    assert all(a[2][1] == b[2][0] for a, b in pairwise(records))
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels", nargs="+", type=int, default=range(108))
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--parts", type=int)
    parser.add_argument(
        "--method", choices=("fitted", *BANK_FILES), default="fitted"
    )
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    curve.facets()
    saved = {}
    if args.audit or args.parts is None and REPLAY.exists():
        records = manifest()
        if args.audit:
            totals = [sum(r[2][k] for r in records) for k in (3, 4, 5)]
            print(
                f"{len(records)} pieces cover 108 closed panels. Accepted counts {totals}."
            )
            sys.exit(0)
        tasks = [(p, m) for p, m, _ in records if p[0] in args.panels]
        saved = {p: values for p, _, values in records}
    else:
        n = args.parts or 1
        tasks = [((i, j, n), args.method) for i in args.panels for j in range(n)]
    assert tasks
    failures = 0
    with ProcessPoolExecutor(args.jobs) as pool:
        futures = {pool.submit(verify, piece, method): piece for piece, method in tasks}
        for f in as_completed(futures):
            try:
                values = f.result()
                if saved:
                    piece = futures[f]
                    assert values[:3] == piece and values[3:] == saved[piece], (
                        piece,
                        values[3:],
                        saved[piece],
                    )
                print(*values, sep="\t", flush=True)
            except RuntimeError as exc:
                print("Unresolved", *futures[f], exc, sep="\t", flush=True)
                failures += 1
    if failures:
        sys.exit(f"{failures} unresolved pieces")
