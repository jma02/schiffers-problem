"""Verify axial supports at 2.28 and 2.29 inside the preliminary polygon."""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import cache
from pathlib import Path
from importlib import import_module
from unittest.mock import patch

import numpy as np

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
previous = import_module("264-axial-caps")
axial = previous.axial
project = axial.project
HIGH = F(229, 100)
LOW = F(57, 25)
RIGHT = {HIGH: F(5, 16), LOW: F(7, 32)}
LEFT = F(0)
weights = json.loads((directory / "278-rows.json").read_text())


def pieces(a):
    assert a in RIGHT
    for side, band, stripe, (l, r, bottom, top) in axial.regions():
        if a == LOW and side < 0:
            continue
        l = max(l, axial.SIDE_CAP[side] + (LEFT if side < 0 else RIGHT[a]))
        if a == LOW:
            r = min(r, axial.SIDE_CAP[1] + RIGHT[HIGH])
        cell = l, r, bottom, top
        if l < r and not axial.outside(side, cell):
            yield side, band, stripe, cell


@cache
def trained_bank(a, side, band, rear_edge):
    tag = "edge" if rear_edge else "main"
    rows = weights[f"{a} {side} {band} {tag}"]
    with patch.object(previous, "RADIUS", a):
        _, engine, base = previous.expanded_bank.__wrapped__(side, band)
    return rows, engine, project.paired.lib.augment(a, tuple(v[:0] for v in base), rows)


def check_cell(cell):
    data = project.prepare(cell)
    gram, linear = data[0]
    queue = [(0.0, 1.0, 0)]
    leaves = nodes = 0
    while queue:
        lo, hi, depth = queue.pop()
        mid = (lo + hi) / 2
        transform = project.transfer(mid)
        normal = transform @ gram @ transform.T
        rhs = transform @ linear
        middle_pass = whole_pass = False
        for ridge in (0.025, 0.125, 0.002, 2**-14):
            trial = normal.copy()
            ix = np.arange(6)
            trial[:, ix, ix] *= 1 + ridge
            dual = np.linalg.solve(trial, rhs)
            whole_pass, count = project.projective_test(data, dual, (lo, hi))
            nodes += count
            if whole_pass:
                break
            if not middle_pass:
                middle_pass, count = project.projective_test(data, dual, (mid,))
                nodes += count
        if whole_pass:
            leaves += 1
        elif not middle_pass or depth == 10:
            return False, leaves, nodes
        else:
            queue.extend(((lo, mid, depth + 1), (mid, hi, depth + 1)))
    return True, leaves, nodes


def verify(a, task):
    side, _, stripe, _ = task
    edge = side < 0 and stripe == 0

    def bank(s, b):
        return trained_bank(a, s, b, edge)

    with patch.multiple(axial, A=a, make_bank=bank), patch.object(project, "verify", check_cell):
        return axial.run(task)


def audit():
    with (directory / "278-replay.tsv").open() as f:
        saved = list(csv.DictReader(f, delimiter="\t"))
    assert all(F(row["radius"]) in RIGHT for row in saved)
    for a in (HIGH, LOW):
        expected = {t[:3]: t[3] for t in pieces(a)}
        seen = {}
        totals = [0, 0, 0, 0]
        for row in saved:
            if F(row["radius"]) != a:
                continue
            key = tuple(int(row[k]) for k in ("side", "band", "stripe"))
            assert key not in seen
            seen[key] = tuple(F(row[k]) for k in ("x_lower", "x_upper", "y_lower", "y_upper"))
            for j, label in enumerate(("spatial", "outside", "curvature", "projective")):
                count = int(row[label])
                assert count >= 0
                totals[j] += count
        assert seen == expected and len(seen) > 0
        print(f"{a} covered {len(seen)} regions. Work totals {totals}.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--audit", action="store_true")
    p.add_argument("--radius", type=F, choices=(HIGH, LOW))
    args = p.parse_args()
    if args.audit:
        audit()
        sys.exit()
    radii = (HIGH, LOW) if args.radius is None else (args.radius,)
    with ProcessPoolExecutor(args.jobs) as pool:
        todo = {pool.submit(verify, a, t): a for a in radii for t in pieces(a)}
        for future in as_completed(todo):
            print(todo[future], *future.result(), sep="\t", flush=True)
