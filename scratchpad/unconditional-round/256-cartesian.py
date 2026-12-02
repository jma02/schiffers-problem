"""Cover a raised-graph quarter in physical abscissa and vertical offset."""

import json
import sys
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
cart = import_module("251-cartesian-lift")
lift = import_module("245-translated-enclosure")
pair = cart.pair
RADIUS = F(447, 200)
ROWS = json.loads(Path(__file__).with_name("256-phase-rows.json").read_text())


@cache
def bank_for(i):
    base = pair.lib.BASE_BANK(RADIUS, 0, 1)
    raw = [
        (32 * l, e, 16 * k)
        for l in (4, 6, 8, 12)
        for e in (50, 90, 130, 166)
        for k in (4, 6, 8, 10, 12)
    ]
    for panel in (i - 1, i, i + 1):
        raw.extend(tuple(v / 4 for v in row) for row in ROWS.get(str(panel), ()))
    return pair.lib.augment(
        RADIUS, tuple(z[:0] for z in base), list(dict.fromkeys(raw))
    )


def run(job):
    kind, i, j = job
    assert kind in ("graph", "fine", "fringe")
    lift.RADIUS = pair.A = RADIUS
    pair.setup()
    pair.location.cache_clear()
    pair.corners.cache_clear()
    lift.configure()
    cuts = lift.graph_region()
    l, r = cuts[i : i + 2]
    n = 32 if kind == "fine" else lift.parts(i)
    x, x1 = (l + (r - l) * h / n for h in (j, j + 1))
    # Verify the local support separation and panel Taylor identities.
    lift.engine.CUTS[i : i + 2] = [x, x1]
    lift.engine.panel.cache_clear()
    lift.engine.panel(i)
    rows = lift.wider_rows() if kind == "fringe" else lift.ORIGINAL_ROWS()
    min_y = min(pair.spline.graph(z)[0] for z in (x, x1))
    top = (
        min(max((h - u * z) / v for z in (x, x1)) for u, v, h in rows if v > 0) - min_y
    )
    top = F((top * 8192).__ceil__(), 8192)
    if top < lift.SHIFT:
        return 0, 0, 0
    # The 244 checker interpolates in physical x and in e=y-Y(x).
    active = bank_for(i)
    pair.bank = cart.bank = lambda: active
    todo = [((x, x1, lift.SHIFT, top), 0)]
    leaves = curves = deep = 0
    while todo:
        cell, depth = todo.pop()
        ok, count = cart.solve(cell, 10)
        deep = max(deep, depth)
        if ok:
            leaves += 1
            curves += count
            continue
        if depth >= 18:
            raise ValueError(f"Unresolved Cartesian box {cell}")
        axis = 2 if cell[3] - cell[2] > cell[1] - cell[0] else 0
        a, b = list(cell), list(cell)
        a[axis + 1] = b[axis] = (a[axis] + a[axis + 1]) / 2
        todo.extend([(tuple(a), depth + 1), (tuple(b), depth + 1)])
    return leaves, curves, deep
