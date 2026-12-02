"""Exclude contacts at least 1/8 above three fixed 296 panels inside W at a=2.305.

The tested x interval is [-1/8,1/8]. The polygon supplies the conditional
vertical search region. The 296 graph and its knots stay fixed while the
multiplier positivity and the physical energy use radius 461/200.

From offset zero the ordinary and directional runs each returned 12 unresolved
quarters. From offset 1/8 the directional run certified all 12. The resulting
contact exclusion is conditional on location inside the displayed polygon.
"""

import argparse
import csv
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import nullcontext
from fractions import Fraction as F
from functools import cache, partial
from importlib import import_module
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
wall = import_module("296-fitted-walls")
energy = import_module("303-multiplier-limit")
tail = import_module("301-forward-tail")
RADIUS = F(461, 200)
PANELS = (46, 47, 48)
REJECTED = {(46, 265, 1911), (47, 256, 1833), (48, 256, 1833), (48, 260, 1865)}


@cache
def selected_rows():
    original = [(i, *v[:2]) for i in PANELS for v in wall.ROWS[str(i)]]
    rejected = energy.failing_rows(RADIUS, original)
    assert len(rejected) == len(REJECTED) and set(rejected) == REJECTED
    rows = {
        str(i): [v for v in wall.ROWS[str(i)] if (i, *v[:2]) not in REJECTED]
        for i in PANELS
    }
    assert [len(rows[str(i)]) for i in PANELS] == [29, 28, 27]
    return rows


def verify(piece, method="directional", lower=F(1, 8), *, rows=None):
    i, j, n = piece
    assert i in PANELS and n == 4 and 0 <= j < n
    assert method in ("ordinary", "directional")
    assert lower in (F(0), F(1, 8))
    moments = (
        patch.object(tail.front, "prepare", partial(tail.prepare, radius=RADIUS))
        if method == "directional"
        else nullcontext()
    )
    rear = wall.curve.wall.rear
    original = rear.run

    def run_with_floor(*args, **kwargs):
        with patch.object(rear, "OFFSET", lower):
            return original(*args, **kwargs)

    with (
        patch.object(wall.curve, "RADIUS", RADIUS),
        patch.object(wall, "ROWS", selected_rows() if rows is None else rows),
        moments,
        patch.object(rear, "run", run_with_floor),
    ):
        return wall.verify(piece, "fitted")


def manifest(path=directory / "303-shoulder.tsv", lower=F(1, 8)):
    wall.curve.wall.guard.configure()
    cuts = wall.curve.cuts()
    assert cuts[46:50] == [F(-1, 8), F(0), F(3, 32), F(1, 8)]
    caps = wall.curve.wall.guard.ORIGINAL_ROWS()
    records = {}
    approved = [(i, j, 4) for i in PANELS for j in range(4)]
    with path.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            job = tuple(int(row[k]) for k in ("panel", "part", "parts"))
            assert job == approved[len(records)]
            i, j, n = job
            l, r = cuts[i : i + 2]
            x, z = (l + (r - l) * q / n for q in (j, j + 1))
            assert (x, z) == (F(row["left"]), F(row["right"]))
            mid = (x + z) / 2
            y, slope, second = wall.curve.graph(mid)
            assert second <= 0
            for t in (x, z):
                dx = t - mid
                assert wall.curve.graph(t)[:2] == (
                    y + slope * dx + second * dx**2 / 2,
                    slope + second * dx,
                )
            floor = min(wall.curve.graph(q)[0] for q in (x, z))
            roof = min(
                max((wall.curve.wall.WIDE * h - u * q) / v for q in (x, z))
                for u, v, h in caps
                if v > 0
            )
            top = F(((roof - floor) * 1024).__ceil__(), 1024)
            assert F(row["min_offset"]) == lower <= top == F(row["max_offset"])
            assert row["method"] == "directional"
            work = tuple(int(row[k]) for k in ("spatial", "curvature", "projective"))
            assert min(work) > 0
            records[job] = (x, z, top, *work)
    assert list(records) == approved
    assert all(a[1] == b[0] for a, b in pairwise(records.values()))
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument(
        "--zero-offset",
        choices=("ordinary", "directional"),
        help="repeat the lower-offset diagnostic",
    )
    options = parser.parse_args()
    selected_rows()
    saved = manifest()
    if options.audit:
        totals = [sum(v[k] for v in saved.values()) for k in (3, 4, 5)]
        print(
            f"Inside W at a=461/200, {len(saved)} quarters cover offsets from 1/8 on panels 46–48. Counts {totals}."
        )
    else:
        method, lower = (
            (options.zero_offset, F(0))
            if options.zero_offset
            else ("directional", F(1, 8))
        )
        unresolved = 0
        with ProcessPoolExecutor(options.jobs) as pool:
            futures = {pool.submit(verify, task, method, lower): task for task in saved}
            for future in as_completed(futures):
                try:
                    row = future.result()
                except RuntimeError as exc:
                    if not options.zero_offset:
                        raise
                    print("Unresolved", *futures[future], exc, sep="\t", flush=True)
                    unresolved += 1
                else:
                    if not options.zero_offset:
                        assert row[3:] == saved[row[:3]]
                    print(*row, sep="\t", flush=True)
        if unresolved:
            sys.exit(f"{unresolved} of {len(saved)} quarters unresolved")
