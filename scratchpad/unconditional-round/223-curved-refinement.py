"""Verify the fitted concave comparison graph for one-wave native disk uniqueness."""

import json
import sys
from argparse import ArgumentParser
from bisect import bisect_right
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from itertools import pairwise
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
old = import_module("216-curved-graph")
lib, poly, jet = old.lib, old.poly, old.jet
RADIUS = F(111, 50)
OFFSETS = {i: old.PRE_OFFSETS[i] + (24 if i in (0, 14) else 32) for i in range(18)}
DILATION = F(65, 64)
RELAXED_ROWS = (2, 5, 6, 7, 9)
BASE_ABSCISSA = old.abscissa
NODES = sorted(
    {old.XL, old.XR}
    | {
        x + d
        for x in old.KNOTS
        for d in (-old.WIDTH, old.WIDTH)
        if old.XL < x + d < old.XR
    }
    | {F(i, 4) for i in range(-18, 24) if old.XL < F(i, 4) < old.XR}
)


def read_data(name):
    return json.loads(Path(__file__).with_name(name).read_text())


SPLINE = read_data("223-spline.json")
SECOND = [F(n, 32768) for n in SPLINE["second_derivatives"]]
HEIGHTS = [F(SPLINE["initial_height"], 32768)]
SLOPES = [F(SPLINE["initial_slope"], 32768)]
assert len(SECOND) == len(NODES) - 1 and all(c <= 0 for c in SECOND)
for (left, right), second in zip(pairwise(NODES), SECOND):
    width = right - left
    HEIGHTS.append(HEIGHTS[-1] + width * SLOPES[-1] + second * width**2 / 2)
    SLOPES.append(SLOPES[-1] + width * second)


def reference_graph(x):
    # The two outside pieces continue the first and last quadratics.
    i = min(max(bisect_right(NODES, x) - 1, 0), len(SECOND) - 1)
    dx = x - NODES[i]
    return (
        HEIGHTS[i] + SLOPES[i] * dx + SECOND[i] * dx**2 / 2,
        SLOPES[i] + SECOND[i] * dx,
        SECOND[i],
    )


def graph(x):
    y, slope, second = reference_graph(x)
    start = F(179, 32)
    dx = max(x - start, F(0))
    return y - dx**2 / 8, slope - dx / 4, second - (F(1, 4) if x > start else 0)


WEIGHTS = read_data("223-graph-weights.json")
PRE_WEIGHTS = read_data("223-pre-weights.json")


@lru_cache(maxsize=256)
def bank_for_panel(i, band):
    x, _, slope, _, _, _ = old.panel(i)
    j = min(max(bisect_right(main_cuts(), x) - 1, 0), len(main_cuts()) - 2)
    panels = (97, 98) if j == 98 else (j,)
    choices = dict.fromkeys(
        tuple(row) for k in panels for row in WEIGHTS.get(str(k), ())
    )
    return lib.augment(
        RADIUS,
        lib.BASE_BANK(RADIUS, float(-slope), 1),
        sorted(choices) if band else list(choices),
    )


@lru_cache(maxsize=64)
def pre_bank(a, u, v):
    prior = read_data("216-pre-weights.json").get(f"{u:g},{v:g}", ())
    base = lib.augment(a, lib.bank(a, u, v), prior)
    i = next(i for i, (nx, ny, _) in enumerate(poly.FACETS) if (nx, ny) == (u, v))
    return lib.augment(a, base, PRE_WEIGHTS.get(str(i), ()))


def expanded_rows():
    return [(u, v, h * DILATION) for u, v, h in poly.FACETS]


@lru_cache(maxsize=1)
def main_cuts():
    left, right = -poly.FACETS[0][2], poly.FACETS[14][2]
    return sorted(
        {left, right}
        | set(NODES)
        | {F(i, 8) for i in range(-40, 48) if left < F(i, 8) < right}
    )


def band_abscissa(i, ri, ti, nr, nt):
    x, valid = BASE_ABSCISSA(i, ri, ti, nr, nt)
    cuts = main_cuts()
    if old.CUTS[i] >= cuts[0] and old.CUTS[i + 1] <= cuts[-1]:
        # For y>=0 the upper faces determine the top of the inner polygon.
        cap = np.minimum.reduce(
            [(jet.const(h) - jet.const(u) * x).lo for u, v, h in poly.FACETS if v]
        )
        valid &= old.ORDINARY.wall.geometry(ri, ti, nr, nt, 0, 1).hi >= cap
    return x, valid


def configure():
    lib.configure(RADIUS, OFFSETS)
    jet.bank = pre_bank
    old.A = RADIUS
    old.graph = graph


def set_graph_region(band):
    cuts = main_cuts()
    if band:
        outer_left = -expanded_rows()[0][2]
        old.CUTS = sorted(
            set(cuts)
            | {outer_left}
            | {F(i, 8) for i in range(-40, 48) if outer_left < F(i, 8) < cuts[0]}
        )
    else:
        old.CUTS = cuts
    assert len(old.CUTS) - 1 == (100 if band else 99)
    assert min(graph(x)[0] for x in (old.CUTS[0], old.CUTS[-1])) > 0
    old.GUARDS = old.RIGHT_GUARDS = poly.grid.reflected(
        expanded_rows() if band else poly.FACETS
    )
    old.abscissa = band_abscissa if band else BASE_ABSCISSA
    old.rows_for = lambda i: bank_for_panel(i, band)
    old.panel.cache_clear()


def verify_geometry():
    for band in (False, True):
        set_graph_region(band)
        for i, (left, right) in enumerate(pairwise(old.CUTS)):
            old.panel(i)
            for x in (left, (left + right) / 2, right):
                values = graph(x)
                assert all(isinstance(value, F) for value in values)
                if x <= F(179, 32):
                    assert values[:2] == reference_graph(x)[:2]
    print(
        "Rational endpoint identities and support separation verified on all 199 panels."
    )


def certify_inner(i, part=None):
    if i != 96:
        if part is not None:
            raise ValueError("only inner panel 96 has subintervals")
        old.certify_panel(i)
        return
    lo, hi = old.CUTS[i : i + 2]
    for j in range(8) if part is None else (part,):
        if not 0 <= j < 8:
            raise ValueError("subinterval outside panel 96")
        lower = lo + (hi - lo) * j / 8
        upper = lo + (hi - lo) * (j + 1) / 8

        def restricted(index, ri, ti, nr, nt, lower=lower, upper=upper):
            x, valid = BASE_ABSCISSA(index, ri, ti, nr, nt)
            a = np.maximum(x.lo, jet.const(lower).lo)
            b = np.minimum(x.hi, jet.const(upper).hi)
            return old.Iv(a, np.maximum(a, b)), valid & (a <= b)

        old.abscissa = restricted
        try:
            old.certify_panel(i)
        finally:
            old.abscissa = BASE_ABSCISSA


def certify_pre(i, strip=None, part=None):
    if i not in RELAXED_ROWS:
        lib.certify_row(i, strip, part)
        return
    if strip not in (None, 0) or part is not None:
        raise ValueError("this face consists of one cone piece")
    facet = tuple(map(poly.dyadic, expanded_rows()[i]))
    jet.certify_support(RADIUS, facet, poly.OUTER + poly.cone_edges(i))


def axial_trim():
    # The positive-axis checker reflects to y>=0. The lower cone edge is
    # then automatic at x>=the positive cap. The upper edge is covered here.
    cone = poly.cone_edges(14)
    upper = [(x, y) for x, y, _ in cone if y > 0]
    assert len(upper) == 1 and all(x < 0 for x, _, _ in cone)
    u, v = upper[0]
    guards = poly.grid.reflected(expanded_rows()) + [(-u, -v, poly.dyadic(poly.PAD))]
    jet.certify_support(RADIUS, tuple(map(poly.dyadic, poly.FACETS[14])), guards)


def spectrum():
    rows = expanded_rows()
    for j in range(-20, 25):
        t = F(j, 4)
        y, slope, _ = reference_graph(t)
        row = (-slope, F(1), y - t * slope)
        if row not in rows:
            rows.append(row)
    counts, cells = poly.spectrum.count(rows, F(1, 24))
    assert (counts, cells) == ([2, 0], 16904)
    print(f"{cells} upper cut cells, even and odd counts bounded by {counts}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--row", type=int, choices=range(18))
    mode.add_argument("--panel", type=int, choices=range(99))
    mode.add_argument("--band", type=int, choices=range(100))
    mode.add_argument("--geometry", action="store_true")
    mode.add_argument("--trim", action="store_true")
    mode.add_argument("--coarse", action="store_true")
    mode.add_argument("--spectrum", action="store_true")
    parser.add_argument("--strip", type=int)
    parser.add_argument("--part", type=int)
    args = parser.parse_args()
    if args.part is not None and args.strip is None and args.panel != 96:
        parser.error("--part requires a row strip or --panel 96")
    if args.strip is not None and args.row is None:
        parser.error("--strip requires --row")
    configure()
    old.ORDINARY.wall.verify_constants()
    if args.geometry:
        verify_geometry()
    elif args.coarse:
        lib.certify_coarse()
    elif args.spectrum:
        spectrum()
    elif args.trim:
        axial_trim()
    elif args.row is not None:
        certify_pre(args.row, args.strip, args.part)
    elif args.panel is not None:
        set_graph_region(False)
        certify_inner(args.panel, args.part)
    elif args.band is not None:
        set_graph_region(True)
        old.certify_panel(args.band)
    else:
        verify_geometry()
        lib.certify_coarse()
        for i in range(18):
            certify_pre(i)
        axial_trim()
        for band in (False, True):
            set_graph_region(band)
            for i in range(len(old.CUTS) - 1):
                if band:
                    old.certify_panel(i)
                else:
                    certify_inner(i)
        spectrum()
        print(f"Certified one-wave native-disk uniqueness for kR <= {RADIUS}.")
