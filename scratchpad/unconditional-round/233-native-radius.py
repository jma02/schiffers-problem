"""Check one-wave uniqueness at electrical radius 2.221 with the fitted graph."""

import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
previous = import_module("223-curved-refinement")
RADIUS = F(2221, 1000)
START, SECOND_START = F(19, 4), F(43, 8)
RELAXED_ROWS = tuple(sorted({*previous.RELAXED_ROWS, 4}))


def graph(x):
    y, slope, curvature = previous.reference_graph(x)
    d = max(x - START, F(0))
    e = max(x - SECOND_START, F(0))
    return (
        y - d**2 / 16 - e**2 / 8,
        slope - d / 8 - e / 4,
        curvature - (F(1, 8) if d else 0) - (F(1, 4) if e else 0),
    )


def configure():
    previous.RADIUS = RADIUS
    previous.graph = graph
    previous.RELAXED_ROWS = RELAXED_ROWS
    previous.configure()
    previous.old.ORDINARY.wall.verify_constants()


def verify_geometry():
    for band in (False, True):
        previous.set_graph_region(band)
        cuts = previous.old.CUTS
        assert START in cuts and SECOND_START in cuts
        for i, (left, right) in enumerate(pairwise(cuts)):
            x, y, slope, curvature, _, _ = previous.old.panel(i)
            assert all(isinstance(value, F) for value in (x, y, slope, curvature))
            for t in (left, right):
                assert graph(t)[1] == slope + curvature * (t - x)
    print("Rational identities and tangent separation checked on all 199 panels.")


def subdivided_panel(index):
    previous.set_graph_region(False)
    engine = previous.old
    original = engine.CUTS
    left, right = original[index : index + 2]
    step = (right - left) / 16
    try:
        for j in range(16):
            engine.CUTS = list(original)
            engine.CUTS[index : index + 2] = [left + step * j, left + step * (j + 1)]
            engine.panel.cache_clear()
            previous.bank_for_panel.cache_clear()
            engine.certify_panel(index)
    finally:
        engine.CUTS = original
        engine.panel.cache_clear()
        previous.bank_for_panel.cache_clear()


def pieces():
    for i in range(18):
        for j in range(len(previous.poly.strip_guards(i))):
            count = previous.lib.fit.SPLIT_COUNTS.get(
                (i, j), 16 if (i, j) == (17, 6) else 1
            )
            for part in range(count):
                yield ("row", i, j, part if count > 1 else None)
    yield ("trim",)
    yield from (("panel", i) for i in range(99))
    yield from (("band", i) for i in range(100))


def check(piece):
    kind, *args = piece
    if kind == "row":
        previous.certify_pre(*args)
    elif kind == "trim":
        previous.axial_trim()
    elif kind in ("panel", "band"):
        previous.set_graph_region(kind == "band")
        previous.old.certify_panel(*args)
    else:
        raise ValueError(f"Unknown supporting piece {kind}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--row", type=int, choices=range(18))
    mode.add_argument("--trim", action="store_true")
    mode.add_argument("--panel", type=int, choices=range(99))
    mode.add_argument("--band", type=int, choices=range(100))
    mode.add_argument("--coarse", action="store_true")
    mode.add_argument("--geometry", action="store_true")
    mode.add_argument("--spectrum", action="store_true")
    parser.add_argument("--strip", type=int)
    parser.add_argument("--part", type=int)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--subdivide", action="store_true")
    args = parser.parse_args()
    if args.part is not None and args.strip is None:
        parser.error("--part requires --strip")
    if args.strip is not None and args.row is None:
        parser.error("--strip requires --row")
    if args.subdivide and args.panel is None:
        parser.error("--subdivide requires --panel")
    if args.workers < 1:
        parser.error("--workers must be positive")
    configure()
    if args.row is not None:
        check(("row", args.row, args.strip, args.part))
    elif args.trim:
        check(("trim",))
    elif args.panel is not None:
        if args.subdivide:
            subdivided_panel(args.panel)
        else:
            check(("panel", args.panel))
    elif args.band is not None:
        check(("band", args.band))
    elif args.coarse:
        previous.lib.certify_coarse()
    elif args.geometry:
        verify_geometry()
    elif args.spectrum:
        previous.spectrum()
    else:
        verify_geometry()
        previous.lib.certify_coarse()
        if args.workers == 1:
            for piece in pieces():
                check(piece)
        else:
            from concurrent.futures import ProcessPoolExecutor
            from multiprocessing import get_context

            with ProcessPoolExecutor(
                args.workers, mp_context=get_context("spawn"), initializer=configure
            ) as pool:
                for _ in pool.map(check, pieces()):
                    pass
        previous.spectrum()
        print(f"Certified one-wave native-disk uniqueness for kR <= {RADIUS}.")
