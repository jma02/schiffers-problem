"""Check the preliminary guards for a vertically translated enclosure at 2.23."""

import argparse
import contextlib
import io
import re
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
previous = import_module("237-native-radius")
roof = previous.roof
engine = previous.engine
RADIUS = F(223, 100)
SHIFT = F(1, 16)
WIDEN = F(33, 32)
ORIGINAL_ROWS = roof.expanded_rows


def lifted_graph(x):
    height, slope, second = previous.curve(x, previous.TIP)
    return height + SHIFT, slope, second


def configure():
    previous.RADIUS = RADIUS
    previous.configure(RADIUS, True, "237-weights.json")
    roof.graph = engine.graph = lifted_graph


def wider_rows():
    return [(u, v, WIDEN * c) for u, v, c in ORIGINAL_ROWS()]


def graph_region():
    previous.region(True)
    engine.abscissa = roof.BASE_ABSCISSA
    engine.rows_for = lambda i: roof.bank_for_panel(i, False)
    return list(engine.CUTS)


def geometry():
    configure()
    cuts = graph_region()
    rows = roof.expanded_rows()
    left, right = -rows[0][2], rows[14][2]
    assert (cuts[0], cuts[-1]) == (left, right)
    smallest_gap = None
    for i, (l, r) in enumerate(pairwise(cuts)):
        x, height, slope, second, _, _ = engine.panel(i)
        height -= SHIFT
        assert second <= 0
        for t in (l, r):
            assert previous.curve(t, previous.TIP)[1] == slope + second * (t-x)
        # The physical graph lies below the nonaxial caps of Q after centering.
        for nx, ny, cap in rows:
            if not ny:
                continue
            test = [l, r]
            if second:
                root = x - (nx + ny*slope)/(ny*second)
                if l < root < r:
                    test.append(root)
            for t in test:
                gap = cap - nx*t - ny*(height + slope*(t-x) + second*(t-x)**2/2)
                smallest_gap = gap if smallest_gap is None else min(smallest_gap, gap)
    assert smallest_gap > F(33, 1000)
    print(f"Graph fits all nonaxial caps on {len(cuts)-1} panels; minimum gap {smallest_gap}.")
    # Check the worst translated tangent, on the lower offset, exactly.
    def lowered(x):
        y, slope, second = previous.curve(x, previous.TIP)
        return y - SHIFT, slope, second

    engine.graph = lowered
    engine.panel.cache_clear()
    try:
        for i in range(len(cuts)-1):
            engine.panel(i)
    finally:
        engine.graph = lifted_graph
        engine.panel.cache_clear()
    assert F(5, 2) > RADIUS


def spectrum():
    rows = wider_rows()
    counts, cells = roof.poly.spectrum.count(rows, F(1, 12))
    assert (counts, cells) == ([2, 1], 4806)
    print(f"Widened preliminary polygon: {counts} parity counts on {cells} upper cells.")
    previous.spectrum(False)


def parts(i):
    return 4 if 14 <= i <= 98 else 1


def pieces():
    for item in previous.base.pieces():
        if item[0] == "row":
            _, i, *rest = (v for v in item if v is not None)
            yield "wide", i, *rest
            if i in (0, 14):
                near_front = i == 14 and len(rest) == 2 and rest[0] == 0 and rest[1] < 3
                yield "front" if near_front else "axial", i, *rest
    for i in (0, 14):
        for j in range(48):
            yield "outside", i, j
    for i in range(101):
        for j in range(parts(i)):
            if i == 100 or (i, j) == (20, 3):
                continue
            yield "graph", i, j
        if i == 100 or i == 20:
            for j in range(0 if i == 100 else 24, 32):
                yield "rear" if i == 20 and j >= 27 else "fine", i, j
        for j in range(parts(i)):
            yield "fringe", i, j


def axial_complement(i, j):
    poly = roof.poly
    edges = poly.cone_edges(i)
    (a, b, _), (c, d, margin) = edges
    assert a == c and b == -d and d > 0
    # On the upper half-plane the second inequality is the restrictive one.
    guards = poly.grid.reflected(wider_rows()) + [
        (-c, -d, margin),
        (0, -1, poly.dyadic(poly.PAD - F(j, 8))),
        (0, 1, poly.dyadic(poly.PAD + F(j+1, 8))),
    ]
    assert 48/8 > F(37, 8)  # coarse bound on |y|
    roof.jet.certify_support(RADIUS, tuple(map(poly.dyadic, ORIGINAL_ROWS()[i])), guards)


def outside_original(i, ri, ti, nr, nt):
    x, valid = roof.BASE_ABSCISSA(i, ri, ti, nr, nt)
    caps = [(roof.jet.const(c) - roof.jet.const(u)*x).lo for u, v, c in ORIGINAL_ROWS() if v]
    ordinate = engine.ORDINARY.wall.geometry(ri, ti, nr, nt, 0, 1)
    return x, valid & (ordinate.hi >= np.minimum.reduce(caps))


def graph_piece(kind, i, j):
    cuts = graph_region()
    a, b = cuts[i:i+2]
    n = 32 if kind == "fine" else parts(i)
    cuts[i:i+2] = [a+(b-a)*h/n for h in (j, j+1)]
    engine.CUTS = cuts
    engine.panel.cache_clear()
    roof.bank_for_panel.cache_clear()
    if kind == "fringe":
        engine.GUARDS = engine.RIGHT_GUARDS = roof.poly.grid.reflected(wider_rows())
        engine.abscissa = outside_original
    engine.certify_panel(i)


def verify(piece):
    out = io.StringIO()
    try:
        with contextlib.redirect_stdout(out):
            configure()
            kind, i, *rest = piece
            if kind == "wide":
                with patch.object(roof, "expanded_rows", wider_rows):
                    previous.pre(i, *rest)
            elif kind == "axial":
                previous.pre(i, *rest)
            elif kind == "front":
                _, j = rest
                _, boxes, depth = import_module("246-forward-cap").verify(j)
                return piece, boxes, depth, ""
            elif kind == "rear":
                _, _, boxes, depth = import_module("247-rear-guard").run(*rest)
                return piece, boxes, depth, ""
            elif kind == "outside":
                axial_complement(i, *rest)
            else:
                graph_piece(kind, i, *rest)
        levels = re.findall(r"level (\d+), (\d+) boxes, (\d+) unresolved", out.getvalue())
        assert levels and int(levels[-1][2]) == 0
        return (piece, sum(int(row[1]) for row in levels), int(levels[-1][0]), "")
    except Exception as exc:
        return piece, 0, 0, f"{type(exc).__name__}: {exc} {out.getvalue().splitlines()[-1:]}"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry", action="store_true")
    parser.add_argument("--spectrum", action="store_true")
    parser.add_argument("--coarse", action="store_true")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--piece", nargs="+")
    args = parser.parse_args()
    geometry()
    if args.geometry:
        sys.exit(0)
    if args.coarse:
        roof.lib.certify_coarse()
        sys.exit(0)
    if args.spectrum:
        spectrum()
        sys.exit(0)
    tasks = list(pieces())
    if args.piece:
        prefix = args.piece[0], *map(int, args.piece[1:])
        tasks = [t for t in tasks if t[:len(prefix)] == prefix]
        if not tasks:
            parser.error("no matching piece")
    if args.jobs < 1:
        parser.error("job count must be positive")
    failures = []
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for task in as_completed([pool.submit(verify, t) for t in tasks]):
            piece, boxes, depth, error = task.result()
            print(" ".join(map(str, piece)), boxes, depth, error, sep="\t", flush=True)
            if error:
                failures.append(piece)
    if failures:
        sys.exit(f"{len(failures)} pieces unresolved")
