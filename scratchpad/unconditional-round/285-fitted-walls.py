"""Exclude wall contacts on the 457/200 rational comparison."""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from importlib import import_module
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
curve = import_module("285-fitted-curve")
wall = curve.wall
contact = import_module("274-left-center")
BANK = json.loads((here / "285-fitted-rows.json").read_text())


def verify(piece):
    i = piece[0]
    if i < 17:
        with (
            patch.object(wall, "graph", curve.graph),
            patch.object(contact, "RADIUS", curve.RADIUS),
        ):
            return contact.verify(piece)
    rows = [[v / 8 for v in row] for row in BANK[str(i)]]
    with (
        patch.multiple(
            wall, RADIUS=curve.RADIUS, graph=curve.graph, shifted_cuts=curve.cuts
        ),
        patch.dict(wall.BANK, {str(i): rows}),
        patch.object(wall.forward, "adaptive_cell", contact.check_trained),
    ):
        return wall.verify(piece)


def jobs(panels):
    for i in panels:
        n = 4 if i in (21, 53, 87, 90, 91, 96, 99, 101, 103, 104) else 1
        for j in range(n):
            yield i, j, n


def audit():
    curve.facets()
    cuts = curve.cuts()
    seen, intervals = [], []
    totals = [0, 0, 0]
    with (here / "285-fitted-replay.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            i, j, n = (int(row[k]) for k in ("panel", "part", "parts"))
            l, r = cuts[i : i + 2]
            x, z = (l + (r - l) * t / n for t in (j, j + 1))
            assert x < z and (x, z) == (F(row["x_lower"]), F(row["x_upper"]))
            lower = min(curve.graph(t)[0] for t in (x, z))
            cap = min(
                max((wall.WIDE * c - u * t) / v for t in (x, z))
                for u, v, c in wall.guard.ORIGINAL_ROWS()
                if v > 0
            )
            assert F(row["max_offset"]) == F(((cap - lower) * 1024).__ceil__(), 1024)
            seen.append((i, j, n))
            intervals.append((x, z))
            for k, key in enumerate(
                ("spatial_cells", "curvature_cells", "projective_nodes")
            ):
                count = int(row[key])
                assert count > 0
                totals[k] += count
    assert seen == list(jobs(range(105)))
    assert intervals[0][0] == cuts[0] and intervals[-1][1] == cuts[-1]
    assert all(a[1] == b[0] for a, b in pairwise(intervals))
    print(f"{len(seen)} closed pieces cover 105 panels. Replay totals {totals}.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panels", type=int, nargs="+", default=range(105))
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--audit", action="store_true")
    args = p.parse_args()
    if args.audit:
        audit()
        sys.exit()
    curve.facets()
    failed = 0
    with ProcessPoolExecutor(args.jobs) as pool:
        futures = {pool.submit(verify, t): t for t in jobs(args.panels)}
        for f in as_completed(futures):
            try:
                print(*f.result(), sep="\t", flush=True)
            except RuntimeError as exc:
                print("Unresolved", *futures[f], exc, sep="\t", flush=True)
                failed += 1
    if failed:
        sys.exit(f"{failed} unresolved pieces")
