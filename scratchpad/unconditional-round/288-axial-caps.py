"""Verify the axial support slabs through native radii 2.295 and 2.30."""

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
previous = import_module("278-axial-caps")
axial = previous.axial
project = previous.project
HIGH = F(23, 10)
LOW = F(459, 200)
OFFSETS = {HIGH: {-1: F(1, 32), 1: F(13, 32)}, LOW: {-1: F(0), 1: F(23, 64)}}


def pieces(a):
    for side, band, stripe, (l, r, bottom, top) in axial.regions():
        cap = axial.SIDE_CAP[side]
        l = max(l, cap + OFFSETS[a][side])
        if a == LOW:
            r = min(r, cap + OFFSETS[HIGH][side])
        if a == HIGH and side == -1 and stripe == 0:
            inner = cap + (F(1, 64) if band < 2 else 0), l, bottom, top
            if inner[0] < inner[1] and not axial.outside(side, inner):
                yield side, band, -1, inner
        cell = l, r, bottom, top
        if l < r and not axial.outside(side, cell):
            yield side, band, stripe, cell


def weight_key(a, side, band, stripe):
    return f"{a} {side} {band}" + (" inner" if stripe == -1 else "")


@cache
def bank(a, side, band, inner=False):
    values = json.loads((directory / "288-rows.json").read_text())
    rows = values[weight_key(a, side, band, -1 if inner else 0)]
    with patch.object(previous.previous, "RADIUS", a):
        _, engine, base = previous.previous.expanded_bank.__wrapped__(side, band)
    empty = tuple(v[:0] for v in base)
    return rows, engine, project.paired.lib.augment(a, empty, rows)


def verify(a, task):
    def build(s, b):
        return bank(a, s, b, task[2] == -1)

    with patch.multiple(axial, A=a, make_bank=build), patch.object(project, "verify", previous.check_cell):
        return axial.run(task)


def audit():
    with (directory / "288-replay.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    expected = {(a, *t[:3]): t[3] for a in OFFSETS for t in pieces(a)}
    seen = set()
    weights = json.loads((directory / "288-rows.json").read_text())
    assert set(weights) == {weight_key(*k) for k in expected}
    for row in rows:
        key = F(row["radius"]), *(int(row[k]) for k in ("side", "band", "stripe"))
        assert key not in seen
        seen.add(key)
        assert expected[key] == tuple(F(row[k]) for k in ("x_lower", "x_upper", "y_lower", "y_upper"))
        assert all(int(row[k]) > 0 for k in ("spatial", "curvature", "projective"))
        assert int(row["outside"]) >= 0 and 0 <= int(row["depth"]) <= 12
    assert seen == set(expected)
    for a in OFFSETS:
        for s in (-1, 1):
            selected = [r for r in rows if F(r["radius"]) == a and int(r["side"]) == s]
            totals = [sum(int(r[k]) for r in selected) for k in ("spatial", "outside", "curvature", "projective")]
            print(a, s, len(selected), *totals, sep="\t")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--radius", type=F, choices=tuple(OFFSETS))
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--piece", type=int, nargs="+", metavar="INDEX")
    args = parser.parse_args()
    if args.audit:
        audit()
        sys.exit()
    radii = (args.radius,) if args.radius else tuple(OFFSETS)
    prefix = tuple(args.piece or ())
    tasks = [(a, t) for a in radii for t in pieces(a) if t[:len(prefix)] == prefix]
    if not tasks:
        parser.error("No matching region.")
    tasks.sort(key=lambda z: (z[1][1], z[1][2], z[1][0]))
    with ProcessPoolExecutor(args.jobs) as pool:
        todo = {pool.submit(verify, a, t): (a, t[:3]) for a, t in tasks}
        errors = 0
        for result in as_completed(todo):
            a, key = todo[result]
            try:
                print(a, *result.result(), sep="\t", flush=True)
            except RuntimeError as error:
                print(a, key, error, file=sys.stderr, flush=True)
                errors += 1
    sys.exit(bool(errors))
