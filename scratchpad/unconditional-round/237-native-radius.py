"""Verify one-wave identification with fitted curved supports and an enlarged axial range."""

import json
import sys
from argparse import ArgumentParser
from bisect import bisect_right
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from itertools import pairwise
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
base = import_module("233-native-radius")
roof = base.previous
engine = roof.old
RADIUS = F(89, 40)
INTERMEDIATE = F(2223, 1000)
RIGHT = F(719, 128)
TIP = F(179, 32)
FIRST_GRAPH = base.graph
FIRST_BANK = roof.bank_for_panel
FIRST_SPLINE = roof.HEIGHTS, roof.SLOPES, roof.SECOND
INTERMEDIATE_FIT = {19, 20, 26, 28, 41}
active = None


def read(name):
    return json.loads(Path(__file__).with_name(name).read_text())


def fitted_spline(name="237-spline.json"):
    data = read(name)
    height = [F(data["initial_height"], 32768)]
    slope = [F(data["initial_slope"], 32768)]
    second = [F(n, 32768) for n in data["second_derivatives"]]
    assert len(second) == len(roof.NODES) - 1 and max(second) <= 0
    for (a, b), c in zip(pairwise(roof.NODES), second):
        h = b - a
        height.append(height[-1] + h * slope[-1] + c * h**2 / 2)
        slope.append(slope[-1] + h * c)
    return height, slope, second


def curve(x, start):
    y, slope, second = FIRST_GRAPH(x)
    d = max(x - start, F(0))
    return y - d**2 / 2, slope - d, second - (1 if d else 0)


def graph(x):
    return curve(x, TIP if active[1] else RIGHT)


def configure(a, fitted, weights):
    global active
    if active == (a, fitted, weights):
        return
    active = a, fitted, weights
    roof.HEIGHTS, roof.SLOPES, roof.SECOND = fitted_spline() if fitted else FIRST_SPLINE
    base.RADIUS = a
    base.graph = graph
    base.configure()
    FIRST_BANK.cache_clear()
    roof.pre_bank.cache_clear()
    roof.bank_for_panel = FIRST_BANK
    if weights:
        rows = read(weights)

        @lru_cache(maxsize=128)
        def bank(i, band):
            x = engine.panel(i)[0]
            j = min(max(bisect_right(roof.main_cuts(), x) - 1, 0), 98)
            selected = list(rows.get(str(j), ()))
            if not band:
                selected.extend(rows.get(f"{j}-extra", ()))
            extra = [tuple(k / 4 for k in row) for row in selected]
            return roof.lib.augment(a, FIRST_BANK.__wrapped__(i, band), extra)

        roof.bank_for_panel = bank


def region(band):
    roof.set_graph_region(band)
    if band:
        engine.CUTS = [*engine.CUTS, roof.expanded_rows()[14][2]]
    assert min(graph(x)[0] for x in (engine.CUTS[0], engine.CUTS[-1])) > 0


def pre(i, k, j=None):
    poly = roof.poly
    guards = poly.OUTER + poly.cone_edges(i) + poly.strip_guards(i)[k]
    if (i, k) == (17, 6):
        a = F(21, 4) + F(j, 64)
        b = a + F(1, 64)
        guards += [
            (-1, 0, poly.dyadic(-a + poly.PAD)),
            (1, 0, poly.dyadic(b + poly.PAD)),
        ]
    elif j is not None:
        count = roof.lib.fit.SPLIT_COUNTS[i, k]
        guards += roof.lib.fit.additional_strip(i, k, j, count)
    facet = tuple(map(poly.dyadic, roof.expanded_rows()[i]))
    roof.jet.certify_support(RADIUS, facet, guards)


def count_parts(kind, i, intermediate):
    if kind == "band":
        return 8 if i == 100 else 1
    if intermediate:
        if i in INTERMEDIATE_FIT:
            return 24
        if 16 <= i <= 28 or 68 <= i <= 98:
            return 8
        return 4 if i > 11 else 1
    if i == 19:
        return 40
    if i in (88, 90):
        return 32
    if i == 98:
        return 8
    if 17 <= i <= 29 or 66 <= i <= 97:
        return 16
    if 30 <= i <= 65:
        return 8
    return 4 if i > 11 else 1


def local_panel(kind, i, j, parts):
    region(kind == "band")
    cuts = list(engine.CUTS)
    a, b = cuts[i : i + 2]
    cuts[i : i + 2] = [a + (b - a) * h / parts for h in (j, j + 1)]
    engine.CUTS = cuts
    engine.panel.cache_clear()
    roof.bank_for_panel.cache_clear()
    engine.certify_panel(i)


def pieces(intermediate):
    configure(RADIUS, False, None)
    for issue in base.pieces():
        if issue[0] == "row":
            yield tuple(value for value in issue if value is not None)
    for kind, size in (("panel", 99), ("band", 101)):
        for i in range(size):
            for j in range(count_parts(kind, i, intermediate)):
                yield kind, i, j


def check(job):
    intermediate, piece = job
    kind, i, *rest = piece
    if kind == "row":
        configure(RADIUS, False, None)
        pre(i, *rest)
        return
    if intermediate:
        higher = kind == "band" and i < 100
        weighted = kind == "panel" and i in INTERMEDIATE_FIT
        configure(
            RADIUS if higher else INTERMEDIATE,
            False,
            "237-intermediate-weights.json" if weighted else None,
        )
    else:
        configure(RADIUS, True, "237-weights.json")
    local_panel(kind, i, *rest, count_parts(kind, i, intermediate))


def geometry(intermediate):
    configure(INTERMEDIATE if intermediate else RADIUS, not intermediate, None)
    for band in (False, True):
        region(band)
        cuts = engine.CUTS
        assert len(cuts) == (102 if band else 100) and RIGHT in cuts
        if band:
            assert cuts[-1] == roof.expanded_rows()[14][2]
        for i, (left, right) in enumerate(pairwise(cuts)):
            x, y, slope, curvature, _, _ = engine.panel(i)
            assert all(isinstance(value, F) for value in (x, y, slope, curvature))
            for t in (left, right):
                assert graph(t)[1] == slope + curvature * (t - x)
    print("Rational endpoint identities and tangent separation verified on 200 panels.")


def spectrum(intermediate):
    configure(INTERMEDIATE if intermediate else RADIUS, not intermediate, None)
    if intermediate:
        roof.spectrum()
        return
    rows = roof.expanded_rows()
    for j in range(-20, 25):
        x = F(j, 4)
        y, slope, _ = curve(x, RIGHT)
        row = (-slope, F(1), y - slope * x)
        if row not in rows:
            rows.append(row)
    counts, cells = roof.poly.spectrum.count(rows, F(1, 24))
    assert (counts, cells) == ([2, 0], 16817)
    print(f"{cells} upper cut cells, even and odd counts bounded by {counts}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--piece", nargs="+", metavar="SELECTOR")
    mode.add_argument("--coarse", action="store_true")
    mode.add_argument("--geometry", action="store_true")
    mode.add_argument("--spectrum", action="store_true")
    parser.add_argument("--intermediate", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    configure(RADIUS, False, None)
    if args.coarse:
        roof.lib.certify_coarse()
    elif args.geometry:
        geometry(args.intermediate)
    elif args.spectrum:
        spectrum(args.intermediate)
    else:
        tests = list(pieces(args.intermediate))
        if args.piece:
            prefix = (args.piece[0], *map(int, args.piece[1:]))
            tests = [piece for piece in tests if piece[: len(prefix)] == prefix]
            if not tests:
                parser.error("no matching supporting piece")
        else:
            geometry(args.intermediate)
            roof.lib.certify_coarse()
        jobs = [(args.intermediate, t) for t in tests]
        if args.workers == 1:
            for job in jobs:
                check(job)
        else:
            with ProcessPoolExecutor(args.workers) as pool:
                for _ in pool.map(check, jobs):
                    pass
        if not args.piece:
            spectrum(args.intermediate)
            print(
                f"Certified global native-disk uniqueness through {INTERMEDIATE if args.intermediate else RADIUS}."
            )
