"""Replay the physical wall tests and verify the exact partition at kR=2.26."""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
wall = import_module("265-shifted-roof")
central = json.loads((directory / "265-central-rows.json").read_text())
left = {0, 1, 2, 19, 21}
forward = {62, 63, 64, 65, 66, 67, 68, 69, 71, 72, 73, 74, 99}


def jobs():
    wall.guard.configure()
    cuts = wall.shifted_cuts()
    for i in range(len(cuts) - 1):
        n = 4 if str(i) in central else 1
        for j in range(n):
            yield i, j, n


def run(task):
    i, j, n = task
    if i in left:
        return import_module("268-shifted-left").verify(task)
    if i in forward:
        return import_module("269-forward-shift").run(i)
    if str(i) in central:
        with patch.dict(wall.BANK, {str(i): central[str(i)]}):
            return wall.verify(task)
    return wall.verify(task)


def audit():
    expected = list(jobs())
    cuts = wall.shifted_cuts()
    with (directory / "265-native-replay.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    seen = []
    total = [0, 0, 0]
    for r in rows:
        i, j, n = (int(r[k]) for k in ("panel", "part", "parts"))
        l, u = cuts[i : i + 2]
        ends = [l + (u-l) * t/n for t in (j, j+1)]
        assert list(map(F, [r["x_lower"], r["x_upper"]])) == ends
        seen.append((i, j, n))
        for k, name in enumerate(("spatial_cells", "curvature_cells", "projective_nodes")):
            count = int(r[name])
            assert count > 0
            total[k] += count
    assert sorted(seen) == expected and len(cuts) == 103
    print(f"{len(seen)} pieces cover all 102 panels. Replay totals: {total}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--panels", type=int, nargs="+")
    args = parser.parse_args()
    if args.audit:
        audit()
    else:
        pieces = [p for p in jobs() if args.panels is None or p[0] in args.panels]
        assert pieces
        with ProcessPoolExecutor(args.jobs) as pool:
            for future in as_completed([pool.submit(run, p) for p in pieces]):
                print(*future.result(), sep="\t", flush=True)
