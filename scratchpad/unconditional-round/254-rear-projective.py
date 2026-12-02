"""Projective monopole guards for the original vertically shifted spline."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
front = import_module("250-forward-projective")
pair = front.paired
guard = import_module("245-translated-enclosure")
A = F(447, 200)
WIDEN = F(69, 64)
OFFSET = F(1, 16)
ROWS = json.loads(Path(__file__).with_name("254-rear-rows.json").read_text())


@cache
def energy_rows():
    base = pair.lib.BASE_BANK(A, 0, 1)
    return pair.lib.augment(A, tuple(z[:0] for z in base), ROWS)


def symbols(cell):
    # Supplies graph jets and interpolation errors in the forward checker's layout.
    xl, xr, bl, tp = cell
    xm, bm = (xl + xr) / 2, (bl + tp) / 2
    middle = pair.location(xm, xm, bm, bm)[:3]
    corners = pair.corners(*cell)
    growth, table = corners[0][3:]
    tails = table.copy()
    # 250 uses (1,2,4,2); enlarge the curved derivatives coherently.
    gain = max(g.hi / scale for g, scale in zip(growth, (1, 2, 4, 2)))
    tails[2, 4] = tails[2, 4] * pair.Iv(gain).sqr()
    return middle, [p[:3] for p in corners], tails


def dual(guide, rho):
    gram, linear = guide
    t = front.transfer(rho)
    normal = t @ gram @ t.T
    i = np.arange(6)
    # The ridge only selects candidate duals. Acceptance uses outward arithmetic.
    normal[:, i, i] *= 1 + (0.15 if rho < 0.34 else 0.4)
    return np.linalg.solve(normal, t @ linear)


def check_cell(cell):
    data = front.prepare(cell)
    todo = [(pair.cell_lower(cell), 1.0, 0)]
    leaves = count = 0
    while todo:
        lo, hi, k = todo.pop()
        mid = (lo + hi) / 2
        ok, n = front.projective_test(data, dual(data[0], mid), (lo, hi))
        count += n
        if ok:
            leaves += 1
        elif k == 8:
            return None
        else:
            todo.extend([(mid, hi, k + 1), (lo, mid, k + 1)])
    return leaves, count


def run(panel, part=0, parts=1, widen=F(1), *, max_depth=15):
    """Certify one entire 245 panel or its given equal subdivision."""
    widen = F(widen)
    assert isinstance(part, int) and isinstance(parts, int)
    assert 0 <= part < parts and widen >= 1
    if pair.A != A:
        pair.corners.cache_clear()
        pair.location.cache_clear()
    pair.A = A
    pair.setup.cache_clear()
    pair.setup()
    guard.RADIUS = A
    guard.configure()
    cuts = guard.graph_region()
    assert 0 <= panel < len(cuts) - 1 and pair.w.wall.ORDER == front.N == 24
    a, b = cuts[panel : panel + 2]
    xl, xr = (a + (b - a) * j / parts for j in (part, part + 1))
    rows = guard.ORIGINAL_ROWS()
    lower = min(pair.spline.graph(x)[0] for x in (xl, xr))
    bound = (
        min(max((widen * c - u * x) / v for x in (xl, xr)) for u, v, c in rows if v > 0)
        - lower
    )
    top = F((bound * 1024).__ceil__(), 1024)
    s0, s1 = [pair.spline.graph(x)[1] for x in (xl, xr)]
    sup = lower + OFFSET - max(s * x for s in (s0, s1) for x in (xl, xr))
    assert sup > 0 and sup**2 > A**2 * (1 + max(s0 * s0, s1 * s1))
    todo = [((xl, xr, OFFSET, top), 0)] if top >= OFFSET else []
    count = curves = nodes = 0
    with ExitStack() as scope:
        for mod, key, val in (
            (front, "ROWS", ROWS),
            (front, "setup", lambda: (pair.w, energy_rows())),
            (front, "symbols", symbols),
            (front.projective, "MARGIN", front.MARGIN),
        ):
            scope.enter_context(patch.object(mod, key, val))
        while todo:
            cell, k = todo.pop()
            res = check_cell(cell)
            if res:
                count += 1
                curves += res[0]
                nodes += res[1]
            elif k == max_depth:
                raise RuntimeError(f"unresolved {cell}")
            else:
                todo.extend((z, k + 1) for z in front.split(cell))
    return (panel, part, parts, xl, xr, top, count, curves, nodes)


def verified_panel(panel):
    widen = WIDEN if panel in (19, 20, 21) else F(1)
    return (*run(panel, widen=widen), widen)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    selection = p.add_mutually_exclusive_group()
    selection.add_argument("--all", action="store_true")
    selection.add_argument("--panel", type=int, default=20)
    p.add_argument("--part", type=int, default=0)
    p.add_argument("--parts", type=int, default=1)
    p.add_argument("--widen", type=F, default=F(1))
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    if args.all:
        with ProcessPoolExecutor(args.jobs) as pool:
            for result in pool.map(verified_panel, range(17, 31)):
                print(*result, sep="\t", flush=True)
    else:
        print(
            *run(args.panel, args.part, args.parts, args.widen),
            args.widen,
            sep="\t",
            flush=True,
        )
