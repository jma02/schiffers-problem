"""Replay the wall and parity checks on the polygon fitted at native kR = 2.20."""

import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
conditional = import_module("208-conditional-monopole")
polygon = conditional.polygon
RADIUS = F(11, 5)
CHANGES = {0: 16, 1: -8, 4: 2, 7: 2, 13: 4, 16: 5, 18: 7}
BASE = (*polygon.FACETS, polygon.TRIM)


def extended_hankel(points, nmax):
    base = polygon.walls.wall.hankel(points, min(18, nmax))
    # The base table encloses real and imaginary parts through order 18.
    # Outward recurrence uses the exact positive dyadic radius of each node.
    for n in range(18, nmax):
        base.append(base[n] * (2 * n / conditional.Iv(points)) - base[n - 1])
    return base


def configure():
    polygon.RADIUS = RADIUS
    rows = [(a, b, c + F(CHANGES.get(i, 0), 1024)) for i, (a, b, c) in enumerate(BASE)]
    polygon.FACETS, polygon.TRIM = rows[:-1], rows[-1]
    polygon.cone_edges.cache_clear()
    # The scalar checks, the ordinary two-phase checks and the coarse supports
    # retain order 16. Only the conditional monopole test uses order 24.
    extended = polygon.walls.wall.load_file("182-real-jets")
    extended.wall.ORDER = 24
    extended.wall.hankel = extended_hankel
    conditional.w = extended
    conditional.bank.cache_clear()


# Existing cone-strip numbers. All new internal cut levels are exact dyadics.
SPLIT_COUNTS = {
    (0, 0): 16,
    **{(1, k): 8 for k in (6, 7, 8, 9)},
    **{(14, k): 8 for k in range(5)},
    **{(17, k): 8 for k in (5, 7)},
}


def additional_strip(index, strip, part, count):
    if index == 0:
        lo, hi, axis = F(0), F(3, 2), 1
    elif index == 14:
        lo, hi, axis = F(strip, 4), F(strip + 1, 4), 1
    elif index == 1:
        lo, hi, axis = F(7 + strip, 4), F(8 + strip, 4), 0
    else:
        lo, hi, axis = F(15 + strip, 4), F(16 + strip, 4), 0
    ux, uy = int(axis == 0), int(axis == 1)
    step = (hi - lo) / count
    guards = []
    # Use only internal cut levels. The original cone/strip controls the
    # exterior ends; this also covers the unbounded end of the rear strip.
    if part > 0:
        guards.append((-ux, -uy, polygon.dyadic(-(lo + part * step) + polygon.PAD)))
    if part < count - 1:
        guards.append((ux, uy, polygon.dyadic(lo + (part + 1) * step + polygon.PAD)))
    return guards


def certify_row(index, strip=None, part=None):
    cuts = polygon.strip_guards(index)
    selected = range(len(cuts)) if strip is None else (strip,)
    for k in selected:
        if not 0 <= k < len(cuts):
            raise ValueError("strip outside this face")
        count = SPLIT_COUNTS.get((index, k))
        if count is None:
            if part is not None:
                raise ValueError("this strip has no additional part index")
            conditional.certify_row(RADIUS, index, k)
            continue
        for j in range(count) if part is None else (part,):
            if not 0 <= j < count:
                raise ValueError("part outside this strip")
            print(f"Face {index}, strip {k}, part {j} of {count}", flush=True)
            guards = (
                polygon.OUTER
                + polygon.cone_edges(index)
                + cuts[k]
                + additional_strip(index, k, j, count)
            )
            conditional.certify_support(
                RADIUS, tuple(map(polygon.dyadic, polygon.FACETS[index])), guards
            )


def spectrum():
    counts, cells = polygon.spectrum.count(polygon.FACETS + [polygon.TRIM], F(1, 36))
    assert counts == [2, 0] and cells == 37174
    print(f"{cells} upper cut cells, even and odd counts bounded by {counts}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--row", type=int, choices=range(18))
    modes.add_argument("--trim", action="store_true")
    modes.add_argument("--spectrum", action="store_true")
    parser.add_argument("--strip", type=int)
    parser.add_argument("--part", type=int)
    args = parser.parse_args()
    if args.part is not None and args.strip is None:
        parser.error("--part requires --strip")
    if args.strip is not None and args.row is None:
        parser.error("--strip requires --row")
    configure()
    polygon.walls.wall.verify_constants()
    if args.spectrum:
        spectrum()
    elif args.trim:
        conditional.certify_trim(RADIUS)
    elif args.row is not None:
        certify_row(args.row, args.strip, args.part)
    else:
        for i in range(18):
            certify_row(i)
        conditional.certify_trim(RADIUS)
        spectrum()
        print("Certified one-wave native-disk uniqueness for kR <= 11/5.", flush=True)
