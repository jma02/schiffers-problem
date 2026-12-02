"""Polar support screen and projective completion for the universal envelope."""

import argparse
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import ExitStack
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from math import ceil, floor
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
physical = import_module("245-translated-enclosure")
rear = import_module("254-rear-projective")
A = F(227, 100)
SCALE = F(69, 64)
DEPTH = 6


def raw(piece, limit=DEPTH):
    physical.RADIUS = A
    physical.WIDEN = SCALE
    physical.configure()
    jet = physical.roof.jet
    ordinary = jet.polygon.walls
    assert limit in (6, 7)
    owner, name = (ordinary, "test") if limit == 6 else (jet, "excludes")
    test = getattr(owner, name)
    boxes = []

    def record(a, facet, ri, ti, nr, nt, *args):
        good = test(a, facet, ri, ti, nr, nt, *args)
        if nr == 64 << limit:
            assert a == A and nt == 2 * nr and good.dtype == np.bool_
            boxes.extend((int(r), int(t)) for r, t in zip(ri[~good], ti[~good]))
        return good

    def depth_range(*args):
        return range(limit + 1) if args == (15,) else range(*args)

    with (
        patch.object(jet, "range", depth_range, create=True),
        patch.object(owner, name, record),
    ):
        task, total, depth, error = physical.verify(piece)
    assert task == piece
    if error:
        match = re.fullmatch(
            r"ValueError: unresolved supporting contacts \['.*?level (\d+), (\d+) boxes, (\d+) unresolved'\]",
            error,
        )
        assert match and int(match[1]) == limit and int(match[3]) == len(boxes) > 0, (
            error
        )
    else:
        assert not boxes
    return total, depth, boxes


def individual(piece):
    total, depth, left = raw(piece, 7)
    return piece, total, depth, len(left), []


def tiles(piece, boxes):
    if not boxes:
        return []
    i = piece[1]
    nx, ny, cap = physical.wider_rows()[i]
    assert all(F(float(q)) == q for q in (nx, ny, cap))
    wall = physical.roof.jet.polygon.walls.wall
    nr = 64 << DEPTH
    ri, ti = np.array(boxes).T
    if ny:
        assert ny == 1
        xx = wall.geometry(ri, ti, nr, 2 * nr, 1.0, 0.0)
        ee = wall.geometry(ri, ti, nr, 2 * nr, float(nx), 1.0)
    else:
        xx = wall.geometry(ri, ti, nr, 2 * nr, float(nx), 0.0)
        ee = wall.geometry(ri, ti, nr, 2 * nr, 0.0, 1.0)
    ranges = {}
    # Each enclosing coordinate rectangle is snapped outward to dyadic endpoints.
    for lx, rx, le, re_ in zip(xx.lo, xx.hi, ee.lo, ee.hi):
        for col in range(floor(lx * 8), floor(rx * 8) + 1):
            ll = max(F(col, 8), F(floor(lx * 1024), 1024))
            rr = min(F(col + 1, 8), F(ceil(rx * 1024), 1024))
            low = F(floor(le * 1024), 1024)
            high = F(ceil(re_ * 1024), 1024)
            if ny:
                low = max(low, cap)
            else:
                ll = max(ll, cap)
                low = max(low, F(0))
            if low > high or ll > rr:
                continue
            v = ranges.get(col, (ll, rr, low, high))
            ranges[col] = (
                min(ll, v[0]),
                max(rr, v[1]),
                min(low, v[2]),
                max(high, v[3]),
            )
    return list(ranges.values())


def collect(piece):
    b, d, left = raw(piece)
    cells = tiles(piece, left)
    return piece, b, d, len(left), cells


@cache
def bank(index):
    rows = json.loads(Path(__file__).with_name("262-rows.json").read_text())[str(index)]
    base = rear.pair.lib.BASE_BANK(A, 0, 1)
    return rows, rear.pair.lib.augment(A, tuple(v[:0] for v in base), rows)


def project(index, initial):
    if not initial:
        return 0, 0, 0
    pair = rear.pair
    front = rear.front
    pair.A = A
    pair.setup.cache_clear()
    pair.setup()
    nx, ny, _ = physical.wider_rows()[index]
    vals, rows = bank(index)
    todo = [(c, 0) for c in initial]
    count = curves = charts = 0
    with ExitStack() as scope:
        if ny:
            pair.location.cache_clear()
            pair.corners.cache_clear()
            scope.callback(pair.location.cache_clear)
            scope.callback(pair.corners.cache_clear)
            scope.enter_context(
                patch.object(pair.spline, "graph", lambda x: (-nx * x, -nx, F(0)))
            )
            symbols = rear.symbols
        else:
            assert nx == 1
            symbols = front.symbols
        scope.enter_context(
            patch.multiple(
                front, A=A, ROWS=vals, setup=lambda: (pair.w, rows), symbols=symbols
            )
        )
        scope.enter_context(patch.object(front.projective, "MARGIN", front.MARGIN))
        while todo:
            cell, k = todo.pop()
            res = front.verify(cell)
            if res[0]:
                count += 1
                curves += res[1]
                charts += res[2]
            elif k == 17:
                raise ValueError(f"unresolved {index}: {cell}")
            else:
                todo.extend((c, k + 1) for c in front.split(cell))
    return count, curves, charts


def verify(piece):
    task, b, d, n, cells = collect(piece)
    result = project(piece[1], cells)
    return task, b, d, n, result


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--piece", nargs="+", type=int)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--raw", action="store_true")
    mode.add_argument("--individual", action="store_true")
    args = p.parse_args()
    physical.RADIUS = A
    physical.WIDEN = SCALE
    physical.configure()
    tasks = [p for p in physical.pieces() if p[0] == "wide"]
    assert len(tasks) == 164
    if args.piece:
        tasks = [p for p in tasks if p[1 : 1 + len(args.piece)] == tuple(args.piece)]
    if not tasks:
        p.error("No matching face piece")
    with ProcessPoolExecutor(args.jobs) as pool:
        for f in as_completed(
            [
                pool.submit(
                    individual if args.individual else collect if args.raw else verify,
                    p,
                )
                for p in tasks
            ]
        ):
            p, b, d, n, cells = f.result()
            out = [[str(x) for x in c] for c in cells] if args.raw else cells
            print(json.dumps([p, b, d, n, out]), flush=True)
