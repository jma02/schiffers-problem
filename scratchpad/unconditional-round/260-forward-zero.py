"""Test the unshifted forward graph at 2.25 inside (69/64)Q."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import partial
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
rear = import_module("254-rear-projective")
A = F(9, 4)
WIDE = F(69, 64)
ROWS = json.loads(Path(__file__).with_name("260-forward-rows.json").read_text())


def dual(guide, rho):
    gram, linear = guide
    t = rear.front.transfer(rho)
    normal = t @ gram @ t.T
    i = np.arange(6)
    normal[:, i, i] *= 1 + (0.015625 if rho < 0.35 else 0.08)
    return np.linalg.solve(normal, t @ linear)


def adaptive_cell(cell, ratios=(0.0078125, 0.04, 0.16)):
    front = rear.front
    data = front.prepare(cell)
    left, right, _, _ = cell
    curvature = rear.pair.spline.graph((left + right) / 2)[2]
    slope = max(abs(rear.pair.spline.graph(x)[1]) for x in (left, right))
    # Round down the smallest possible supporting curvature on the full cell.
    floor = float(
        (-curvature / (1 + slope * slope - curvature) * 2**18).__floor__() / 2**18
    )
    todo = [(floor, 1.0, 0)]
    leaves = count = 0
    while todo:
        lo, hi, depth = todo.pop()
        mid = (lo + hi) / 2
        G, E = data[0]
        transfer = front.transfer(mid)
        normal = transfer @ G @ transfer.T
        diag = np.arange(6)
        matched = False
        middle = False
        # Every candidate uses one fixed dual at both endpoints.
        for ratio in ratios:
            trial = normal.copy()
            trial[:, diag, diag] *= 1 + ratio
            coefficients = np.linalg.solve(trial, transfer @ E)
            ok, work = front.projective_test(data, coefficients, (lo, hi))
            count += work
            if ok:
                matched = True
                break
            if not middle:
                ok, work = front.projective_test(data, coefficients, (mid,))
                count += work
                middle |= ok
        if matched:
            leaves += 1
        elif not middle or depth >= 10:
            return None
        else:
            todo.extend([(lo, mid, depth + 1), (mid, hi, depth + 1)])
    return leaves, count


def verify(job):
    i, j, n = job
    rows = ROWS[str(i)]
    cell_test = rear.check_cell if i < 80 else adaptive_cell
    if i >= 90:
        cell_test = partial(
            adaptive_cell, ratios=(0.0001220703125, 0.001953125, 0.015625, 0.125)
        )
    with patch.multiple(
        rear, A=A, OFFSET=F(0), ROWS=rows, dual=dual, check_cell=cell_test
    ):
        rear.energy_rows.cache_clear()
        rear.pair.location.cache_clear()
        rear.pair.corners.cache_clear()
        return rear.run(i, j, n, widen=WIDE)


def jobs():
    return [(i, 0, 1) for i in range(60, 101)]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--panels", nargs="+", type=int)
    opts = p.parse_args()
    todo = [t for t in jobs() if opts.panels is None or t[0] in opts.panels]
    assert todo and opts.jobs >= 1
    with ProcessPoolExecutor(opts.jobs) as pool:
        pend = {pool.submit(verify, t): t for t in todo}
        problems = []
        for f in as_completed(pend):
            try:
                print(*f.result(), sep="\t", flush=True)
            except RuntimeError as exc:
                print("Unresolved", *pend[f], str(exc), sep="\t", flush=True)
                problems.append(pend[f])
    if problems:
        sys.exit(1)
