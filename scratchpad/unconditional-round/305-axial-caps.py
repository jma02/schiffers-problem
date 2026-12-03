"""Check the fixed 2.30 axial support rectangles at a larger native radius."""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
base = import_module("288-axial-caps")
axial = base.axial
project = base.project
paired = project.paired
REFERENCE = F(23, 10)
TARGET = F(4601, 2000)
weights = json.loads((directory / "288-rows.json").read_text())
REPLAY = directory / "305-axial-caps.tsv"


def regions():
    return list(base.pieces(REFERENCE))


def check_geometry(tasks):
    # At y >= b, each upper-facing half-plane gives an upper bound on the
    # outward axial distance.  Their minimum decreases with b on either side.
    supports = axial.initial()
    for side in (-1, 1):
        rows = [(band, cell) for s, band, _, cell in tasks if s == side]
        bands = max(band for band, _ in rows) + 1
        for band in range(bands + 1):
            bottom, top = F(band, 8), F(band + 1, 8)
            if side < 0:
                start = F(37763 if band < 2 else 37635, 8192)
            else:
                start = F(50063, 8192)
            upper = min(
                (h - v * bottom) / (side * u)
                for u, v, h in supports if v >= 0 and side * u > 0
            )
            end = start
            for left, right, lo, hi in sorted(cell for b, cell in rows if b == band):
                assert (lo, hi) == (bottom, top) and left <= end and left < right
                end = max(end, right)
            assert end >= upper
        # The last band has no cells. Its bound covers every larger ordinate.
        assert upper <= start


@cache
def bank(a, side, band, inner):
    rows = weights[base.weight_key(REFERENCE, side, band, -1 if inner else 0)]
    engine = paired.jet.w
    assert paired.A == a and paired.ORDER == project.N == engine.wall.ORDER == 24
    empty = tuple(v[:0] for v in paired.lib.BASE_BANK(a, side, 0))
    return rows, engine, paired.lib.augment(a, empty, rows)


def verify(a, task):
    assert 0 < a <= F(24048255, 10000000)
    side, band, stripe, cell = task

    def build(s, b):
        assert (s, b) == (side, band) and axial.A == paired.A == a
        return bank(a, s, b, stripe == -1)

    def check(now):
        assert axial.A == project.A == paired.A == a
        assert project.ROWS == weights[base.weight_key(REFERENCE, side, band, stripe)]
        return base.previous.check_cell(now)

    # A Cartesian point has radius-independent Hankel and incident-wave symbols.
    # Its angular tail takes the reporting radius separately on every cell.
    engine = paired.jet.w
    original_tail = engine.jets.tail_table

    def checked_tail(radius, anchor):
        assert radius == a and anchor > radius
        return original_tail(radius, anchor)

    axial.initial()
    with (
        patch.multiple(axial, A=a, make_bank=build),
        patch.object(paired, "A", a),
        patch.object(project, "verify", check),
        patch.object(engine.jets, "tail_table", checked_tail),
    ):
        paired.setup.cache_clear()
        paired.setup()
        result = axial.run(task)
    assert result[:3] == (side, band, stripe)
    return (a, side, band, stripe, *cell, *result[3:])


def records():
    with REPLAY.open() as stream:
        return [
            (
                F(r["radius"]),
                *(int(r[k]) for k in ("side", "band", "stripe")),
                *(F(r[k]) for k in ("x_lower", "x_upper", "y_lower", "y_upper")),
                *(int(r[k]) for k in ("spatial", "outside", "curvature", "projective", "depth")),
            )
            for r in csv.DictReader(stream, delimiter="\t")
        ]


def audit(report=True):
    tasks = regions()
    check_geometry(tasks)
    expected = {t[:3]: t[3] for t in tasks}
    assert len(expected) == 57
    rows = records()
    assert len(rows) == len(expected) and {r[1:4] for r in rows} == set(expected)
    for a, side, band, stripe, *values in rows:
        assert a == TARGET and tuple(values[:4]) == expected[side, band, stripe]
        spatial, skipped, curvature, nodes, depth = values[4:]
        assert min(spatial, curvature, nodes) > 0 and skipped >= 0 and 0 <= depth <= 12
    if report:
        for side in (-1, 1):
            selected = [r for r in rows if r[1] == side]
            totals = [sum(r[k] for r in selected) for k in range(8, 12)]
            print(f"Side {side} covers {len(selected)} rectangles with counts {totals}.")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--radius", type=F)
    parser.add_argument("--piece", type=int, nargs=3, action="append")
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if args.audit:
        audit()
        sys.exit(0)
    saved = {}
    if args.radius is None and REPLAY.exists():
        saved = {r[1:4]: r for r in audit(report=False)}
    tasks = regions()
    if args.piece:
        keys = set(map(tuple, args.piece))
        tasks = [t for t in tasks if t[:3] in keys]
        assert len(tasks) == len(keys)
    if saved:
        tasks.sort(key=lambda t: saved[t[:3]][11], reverse=True)
    with ProcessPoolExecutor(args.jobs) as pool:
        futures = {
            pool.submit(verify, saved[t[:3]][0] if saved else args.radius or TARGET, t): t
            for t in tasks
        }
        failures = 0
        for f in as_completed(futures):
            t = futures[f]
            try:
                row = f.result()
                if saved:
                    assert row == saved[t[:3]]
                print(*row, sep="\t", flush=True)
            except RuntimeError as exc:
                print("Unresolved", *t[:3], exc, sep="\t", flush=True)
                failures += 1
    if failures:
        sys.exit(f"{failures} unresolved rectangles")
