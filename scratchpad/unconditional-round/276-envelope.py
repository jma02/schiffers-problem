"""Verify the W envelope using the radial and coarse support hypotheses of 186."""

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

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
old = import_module("262-envelope")
axial = import_module("255-axial-caps")
physical = old.physical
pair = old.rear.pair
front = old.rear.front
SCALE = F(69, 64)
MAX_RADIUS = F(23, 10)
OLD_ROWS = json.loads(Path(__file__).with_name("262-rows.json").read_text())
NEW_ROWS = json.loads(Path(__file__).with_name("276-rows.json").read_text())


@cache
def bank(a, i):
    initial = list(axial.REAR_ROWS) if i == 0 else OLD_ROWS.get(str(i), [])
    if a == F(57, 25):
        pars = initial or old.rear.ROWS
    else:
        pars = list(dict.fromkeys(tuple(row) for row in [*initial, *NEW_ROWS[str(i)]]))
    base = pair.lib.BASE_BANK(a, 0, 1)
    return pars, pair.lib.augment(a, tuple(v[:0] for v in base), pars)


def axial_cell(cell, rear):
    data = front.prepare(cell)
    gram, linear = data[0]
    if rear:
        # A pressure-and-tangency multiplier is independent of curvature.
        normal = gram[:, :4, :4].copy()
        diagonal = np.arange(4)
        normal[:, diagonal, diagonal] *= 1.001
        candidate = np.concatenate(
            [np.linalg.solve(normal, linear[:, :4]), np.zeros((len(linear), 2, 3))],
            axis=1,
        )
        passed, charts = front.projective_test(data, candidate, (0.0, 1.0))
        if passed:
            return True, 1, charts
        if max(cell[1] - cell[0], cell[3] - cell[2]) > F(1, 64):
            return False, 0, charts

    work = [(0.0, 1.0, 0)]
    leaves = nodes = 0
    while work:
        lo, hi, depth = work.pop()
        mid = (lo + hi) / 2
        transfer = front.transfer(mid)
        projected = transfer @ gram @ transfer.T
        rhs = transfer @ linear
        diagonal = np.arange(6)
        for ridge in (0.02,) if depth < 3 else (0.02, 0.001, 1e-12):
            normal = projected.copy()
            normal[:, diagonal, diagonal] *= 1 + ridge
            candidate = np.linalg.solve(normal, rhs)
            passed, charts = front.projective_test(data, candidate, (lo, hi))
            nodes += charts
            if passed:
                break
        if passed:
            leaves += 1
        elif depth == 11:
            return False, leaves, nodes
        else:
            work.extend([(mid, hi, depth + 1), (lo, mid, depth + 1)])
    return True, leaves, nodes


def project(a, i, cells):
    if not cells:
        return 0, 0, 0
    if i != 0:
        return old.project(i, cells)

    # Reflect the independent variable. The reflected outgoing Hankel modes
    # acquire angular parity signs. The incident wave becomes exp(-i*x).
    pair.A = a
    pair.setup.cache_clear()
    pair.setup()
    pars, rows = bank(a, i)
    work = [(c, 0) for c in cells]
    count = leaves = nodes = 0
    with (
        patch.multiple(
            front,
            A=a,
            ROWS=pars,
            setup=lambda: (pair.w, rows),
            symbols=axial.rear_symbols,
        ),
        patch.object(front.projective, "MARGIN", front.MARGIN),
    ):
        while work:
            cell, level = work.pop()
            passed, curves, charts = front.verify(cell)
            if passed:
                count += 1
                leaves += curves
                nodes += charts
            elif level == 17:
                raise ValueError(f"Unresolved left axial contact in {cell}")
            else:
                work.extend((z, level + 1) for z in front.split(cell))
    return count, leaves, nodes


def verify(task):
    a, piece, raw = task
    assert 0 < a <= MAX_RADIUS
    physical.RADIUS = a
    physical.WIDEN = SCALE
    physical.configure()
    polygon = physical.roof.poly
    outer = polygon.outer
    expected = [
        (u, v, SCALE * physical.roof.DILATION * h) for u, v, h in polygon.FACETS
    ]
    assert physical.wider_rows() == expected
    assert all(h > 0 and h * h > a * a * (u * u + v * v) for u, v, h in expected)
    guards = polygon.grid.reflected(
        [
            outer.FINAL_RIGHT,
            outer.LEFT,
            outer.HORIZONTAL,
            outer.FINAL_REAR,
            outer.FRONT,
            *outer.MIDDLE,
        ]
    )
    assert set(guards) <= set(polygon.OUTER)
    assert set(polygon.OUTER) - set(guards) == {(-1, 0, F(21, 4))}
    with (
        patch.object(polygon, "OUTER", guards),
        patch.multiple(old, A=a, bank=lambda i: bank(a, i)),
    ):
        piece, boxes, depth, residual, cells = old.collect(piece)
        if raw:
            result = [[str(q) for q in z] for z in cells]
        else:
            if a == MAX_RADIUS and piece[1] in (0, 14):
                with patch.object(
                    front, "verify", lambda cell: axial_cell(cell, piece[1] == 0)
                ):
                    result = project(a, piece[1], cells)
            else:
                result = project(a, piece[1], cells)
    return [piece, boxes, depth, residual, result]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument(
        "--radius",
        type=F,
        help="Use a single native energy radius instead of the 2.28 replay radii",
    )
    parser.add_argument("--piece", type=int, nargs="+")
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    physical.RADIUS = args.radius or MAX_RADIUS
    physical.WIDEN = SCALE
    physical.configure()
    tasks = [v for v in physical.pieces() if v[0] == "wide"]
    assert len(tasks) == 164 and len(set(tasks)) == len(tasks)
    with Path(__file__).with_name("276-replay.tsv").open() as stream:
        replay = list(csv.DictReader(stream, delimiter="\t"))
    radii = {
        ("wide", *map(int, row["piece"].split(","))): F(row["radius"]) for row in replay
    }
    assert set(radii) == set(tasks) and len(replay) == len(tasks)
    assert min(radii.values()) >= F(57, 25) and max(radii.values()) <= MAX_RADIUS
    if args.piece:
        tasks = [v for v in tasks if v[1 : 1 + len(args.piece)] == tuple(args.piece)]
    if not tasks:
        parser.error("No matching face piece")
    with ProcessPoolExecutor(args.jobs) as pool:
        futures = [
            pool.submit(verify, (args.radius or radii[t], t, args.raw)) for t in tasks
        ]
        for future in as_completed(futures):
            print(json.dumps(future.result()), flush=True)
