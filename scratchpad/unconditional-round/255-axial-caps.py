"""Verify both original axial caps in the wider three-mode guard at native 2.235."""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
project = import_module("250-forward-projective")
wide = import_module("253-three-modes")
A = F(447, 200)
WIDEN = F(69, 64)
SIDE_CAP = {-1: F(37635, 8192), 1: F(46735, 8192)}
ORIGINAL_SYMBOLS = project.symbols
INNER_ROWS = project.ROWS
REAR_ROWS = (
    (768, 198, 98),
    (513, 176, 74),
    (253, 171, -17),
    (288, 201, -24),
    (326, 213, 228),
    (376, 216, 223),
    (538, 209, -40),
    (799, 201, -48),
    (1271, 190, 198),
    (547, 179, 77),
    (257, 170, -14),
    (294, 199, -19),
    (681, 180, 85),
    (377, 139, 22),
    (369, 200, -21),
    (298, 192, 242),
    (1024, 128, 96),
    (2048, 64, 0),
    (2048, 64, 128),
)
FORWARD_ROWS = (
    (
        (214, 154, 116),
        (217, 155, 117),
        (228, 159, 118),
        (245, 162, 117),
        (232, 154, 112),
        (221, 151, 111),
    ),
    (
        (223, 155, 123),
        (226, 157, 123),
        (236, 160, 124),
        (248, 162, 122),
        (229, 153, 118),
        (218, 149, 117),
    ),
    (
        (248, 160, 136),
        (251, 161, 136),
        (259, 163, 136),
        (260, 162, 133),
        (232, 153, 129),
        (223, 150, 129),
    ),
    (
        (380, 145, 156),
        (388, 144, 156),
        (401, 142, 154),
        (349, 147, 149),
        (260, 157, 147),
        (254, 155, 147),
    ),
    (
        (828, 109, 178),
        (829, 109, -79),
        (785, 109, 173),
        (594, 121, 169),
        (475, 130, 174),
        (489, 128, 177),
    ),
    (
        (2048, 100, 192),
        (2048, 100, 200),
        (1411, 88, -841),
        (1235, 100, 196),
        (1351, 99, 200),
    ),
)


@cache
def initial():
    physical = wide.physical
    with (
        patch.multiple(physical, RADIUS=F(9, 4), WIDEN=WIDEN),
        patch.object(physical.previous, "RADIUS", F(9, 4)),
    ):
        wide.configure()
        enclosure = physical.wider_rows()
        assert physical.RADIUS == F(9, 4) and physical.WIDEN == WIDEN
    assert (enclosure[0][2], enclosure[14][2]) == (
        WIDEN * SIDE_CAP[-1],
        WIDEN * SIDE_CAP[1],
    )
    return enclosure


def signs(symbol):
    C, S, P = symbol
    parity = (-1.0) ** np.arange(project.N + 1)
    return C * parity, S * (-parity), project.paired.jet.w.jets.conj(P)


def rear_symbols(cell):
    mid, corners, tails = ORIGINAL_SYMBOLS(cell)
    return signs(mid), [signs(corner) for corner in corners], tails


@cache
def make_bank(side, band):
    initial()
    with patch.object(project.paired, "A", A):
        project.paired.setup()
    lib = project.paired.lib
    engine = project.paired.jet.w
    assert engine.wall.ORDER == project.N == project.paired.ORDER
    if side == -1:
        rows = REAR_ROWS
    else:
        group = min(band // 4, 5)
        core = INNER_ROWS if group < 3 else ()
        near = FORWARD_ROWS[max(0, group - 1) : min(6, group + 2)]
        rows = tuple(dict.fromkeys((*core, *(row for part in near for row in part))))
    base = lib.BASE_BANK(A, side, 0)
    bank = lib.augment(A, tuple(v[:0] for v in base), rows)
    return rows, engine, bank


@contextmanager
def configured(side, band):
    rows, engine, bank = make_bank(side, band)
    symbols = ORIGINAL_SYMBOLS if side == 1 else rear_symbols
    with (
        patch.multiple(
            project, ROWS=rows, A=A, setup=lambda: (engine, bank), symbols=symbols
        ),
        patch.object(project.projective, "MARGIN", project.MARGIN),
    ):
        yield


def outside(side, cell):
    left, right, bottom, _ = cell
    return any(
        min(u * side * left, u * side * right) + v * bottom >= c
        for u, v, c in initial()
        if v >= 0
    )


def regions():
    rows = initial()
    for side in (-1, 1):
        cap = SIDE_CAP[side]
        upper = WIDEN * cap
        xs = [
            cap,
            *(cap + F(j, 8) for j in range(1, 5) if cap + F(j, 8) < upper),
            upper,
        ]
        # A positive upper bevel with u*side>=0 bounds the ordinate on the whole strip.
        maxy = min(
            (c - u * side * cap) / v for u, v, c in rows if v > 0 and u * side >= 0
        )
        bands = (8 * maxy).__ceil__()
        for band in range(bands):
            bottom, top = F(band, 8), F(band + 1, 8)
            for stripe, (left, right) in enumerate(pairwise(xs)):
                cell = left, right, bottom, top
                if not outside(side, cell):
                    yield side, band, stripe, cell


def check_region(side, cell):
    work = [(cell, 0)]
    accepted = skipped = curvature = nodes = deepest = 0
    while work:
        now, depth = work.pop()
        deepest = max(deepest, depth)
        if outside(side, now):
            skipped += 1
            continue
        good, leaves, tree = project.verify(now)
        if good:
            accepted += 1
            curvature += leaves
            nodes += tree
            continue
        if depth == 12:
            raise RuntimeError(
                f"Unresolved at side {side}, physical-coordinate cell {now}"
            )
        work.extend((child, depth + 1) for child in project.split(now))
    return accepted, skipped, curvature, nodes, deepest


def run(task):
    side, band, stripe, cell = task
    with configured(side, band):
        return side, band, stripe, *check_region(side, cell)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--piece", nargs="+", type=int)
    args = p.parse_args()
    tasks = list(regions())
    assert len(tasks) == 114 and sum(task[0] == -1 for task in tasks) == 27
    if args.piece:
        prefix = tuple(args.piece)
        tasks = [t for t in tasks if t[: len(prefix)] == prefix]
        if not tasks:
            p.error("no such axial region")
    with ProcessPoolExecutor(args.jobs) as pool:
        pending = {pool.submit(run, t): t for t in tasks}
        failures = 0
        for done in as_completed(pending):
            try:
                print(*done.result(), sep="\t", flush=True)
            except RuntimeError as error:
                print(error, flush=True)
                failures += 1
    if failures:
        sys.exit(f"{failures} unresolved axial regions")
