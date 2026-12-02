"""Verify the old comparison on the added forward strip at native radius 459/200."""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
reference = import_module("287-fitted-walls")
original = reference.curve
LEFT = F(49295, 8192)
RIGHT = F(49679, 8192)
RADIUS = F(459, 200)
ROWS = json.loads((directory / "292-forward-tip-rows.json").read_text())


def geometry():
    original.wall.guard.configure()
    cuts = original.cuts()
    assert cuts[-1] == LEFT and len(cuts) == 106
    mid = (LEFT + RIGHT) / 2
    height, slope, curvature = original.graph(mid)
    assert curvature < 0
    for x in (LEFT, RIGHT):
        displacement = x - mid
        assert original.graph(x)[:2] == (
            height + slope * displacement + curvature * displacement**2 / 2,
            slope + curvature * displacement,
        )
    return [*cuts, RIGHT]


def verify(job):
    i, j, n = job
    assert i == 105 and 0 <= j < n
    cuts = geometry()
    curve = SimpleNamespace(
        wall=original.wall, graph=original.graph, cuts=lambda: cuts, RADIUS=RADIUS
    )
    with (
        patch.object(reference, "curve", curve),
        patch.dict(reference.ROWS, {"105": ROWS}),
    ):
        return reference.verify(job, "fitted")


def manifest():
    geometry()
    seen = []
    counts = [0, 0, 0]
    caps = original.wall.guard.ORIGINAL_ROWS()
    with (directory / "292-forward-tip-replay.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            i, j, n = (int(row[k]) for k in ("panel", "part", "parts"))
            assert (i, j, n) == (105, len(seen), 12)
            l, r = (LEFT + (RIGHT - LEFT) * q / n for q in (j, j + 1))
            assert (l, r) == (F(row["left"]), F(row["right"]))
            low = min(original.graph(t)[0] for t in (l, r))
            top = (
                min(
                    max((original.wall.WIDE * c - u * t) / v for t in (l, r))
                    for u, v, c in caps
                    if v > 0
                )
                - low
            )
            assert F(row["max_offset"]) == F((top * 1024).__ceil__(), 1024)
            for k, name in enumerate(("spatial", "curvature", "projective")):
                val = int(row[name])
                assert val > 0
                counts[k] += val
            seen.append((i, j, n))
    assert len(seen) == 12
    return seen, counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    jobs, totals = manifest()
    if args.audit:
        print(f"{len(jobs)} exact pieces from {LEFT} to {RIGHT}, counts {totals}.")
    else:
        with ProcessPoolExecutor(args.jobs) as pool:
            for f in as_completed([pool.submit(verify, t) for t in jobs]):
                print(*f.result(), sep="\t", flush=True)
