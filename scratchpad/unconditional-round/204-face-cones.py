"""Certify one-wave identification when the native electrical radius is at most 2.18."""

from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from math import hypot
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
outer = import_module("186-list-two")
walls, grid = outer.walls, outer.grid
spectrum = import_module("205-symmetric-count")
RADIUS = F(109, 50)
TRIM = (F(1, 8), F(1), F(479, 128))
# (32 times the horizontal normal component, vertical component, 128 times the cap).
TABLE = [
    (-32, 0, 560), (10, 1, 526), (-16, 1, 499), (6, 1, 492),
    (3, 1, 475), (-9, 1, 462), (-11, 1, 468), (-18, 1, 513),
    (8, 1, 507), (-20, 1, 530), (-22, 1, 548), (-24, 1, 567),
    (-32, 1, 657), (-2, 1, 458), (32, 0, 702), (-5, 1, 457),
    (0, 1, 463), (12, 1, 558),
]
FACETS = [(F(u, 32), F(v), F(c, 128)) for u, v, c in TABLE]
OUTER = grid.reflected([outer.FINAL_RIGHT, outer.LEFT, outer.HORIZONTAL,
                        outer.FINAL_REAR, outer.FRONT, *outer.MIDDLE, (-1, 0, 21/4)])
# The incoming wave and the containing disk are invariant under reflection in y.
# On the positive axial support the previous verifier already uses only y >= 0.
# Split the long cone sections into overlapping strips to allow parallel replay.
SPLITS = {
    1: (0, [F(n, 4) for n in range(8, 22)]),
    14: (1, [F(n, 4) for n in range(1, 13)]),
    17: (0, [F(n, 4) for n in range(16, 29)]),
}
PAD = F(1, 2**40)


def dyadic(q):
    f = float(q)
    assert F(f) == q
    return f


@lru_cache(maxsize=None)
def cone_edges(index):
    a, b, c = FACETS[index]
    directions = set()
    vertices = set()
    for d, e, f in grid.reflected(FACETS):
        det = a*e-b*d
        if det == 0:
            continue
        x, y = (c*e-b*f)/det, (a*f-d*c)/det
        if all(u*x+v*y <= h for u, v, h in grid.reflected(FACETS)):
            vertices.add((x, y))
            directions.add((c*d-f*a, c*e-f*b, PAD))
    assert len(vertices) == 2
    return [tuple(map(dyadic, row)) for row in sorted(directions)]


def extra_weights(facet):
    nx, ny, _ = facet
    if not ny:
        return ()
    (jl, jh), (yl, yh) = walls.trace.bessel_rows(RADIUS, 1)[0]
    s = float((yl + yh)/(jl + jh))
    angle = 8 if nx > 0 else 7
    candidates = [(round((s + hypot(s, 1)*eta + gap)*256)/256, eta, angle+shift)
                  for eta in (.0859375, .125, .16, .20, .25)
                  for gap in (.0390625, .1015625, .21875) for shift in (-.5, 0, .5)]
    if nx == F(-11, 32):
        candidates.extend((v, e, k) for v in (5.0, 5.1, 5.2, 5.3, 5.4)
                          for e in (.14, .155, .17, .19, .205) for k in (5.5, 5.8, 6.1))
    if nx == F(-9, 16):
        candidates.extend((v, e, k) for v in (5.25, 5.36, 5.46, 5.56, 5.66)
                          for e in (.19, .215, .24, .26) for k in (5.5, 5.9, 6.2))
    return tuple(candidates)


def strip_guards(index):
    if index not in SPLITS:
        return [[]]
    axis, cuts = SPLITS[index]
    ux, uy = int(axis == 0), int(axis == 1)
    result = []
    for lower, upper in zip([None, *cuts], [*cuts, None]):
        strip = []
        if lower is not None:
            strip.append((-ux, -uy, dyadic(-lower+PAD)))
        if upper is not None:
            strip.append((ux, uy, dyadic(upper+PAD)))
        result.append(strip)
    return result


def certify_row(index, strip=None):
    facet = tuple(map(dyadic, FACETS[index]))
    cuts = strip_guards(index)
    selected = range(len(cuts)) if strip is None else [strip]
    for s in selected:
        if not 0 <= s < len(cuts):
            raise ValueError("strip outside this face")
        print(f"Face {index}, strip {s} of {len(cuts)}", flush=True)
        walls.certify_annulus(RADIUS, facet, guards=OUTER + cone_edges(index) + cuts[s],
                              limit=14, ranked="square", extra=extra_weights(FACETS[index]))


def certify_trim():
    walls.certify_annulus(RADIUS, tuple(map(dyadic, TRIM)),
                          guards=[tuple(map(dyadic, r)) for r in grid.reflected(FACETS)],
                          limit=14, ranked="square", extra=extra_weights(TRIM))


def certify_spectrum():
    counts, cells = spectrum.count([*FACETS, TRIM], F(1, 28))
    assert counts == [2, 0] and cells == 22524
    print(f"{cells} upper cells, even and odd counts bounded by {counts}.")


def certify():
    walls.wall.verify_constants()
    for i in range(len(TABLE)):
        certify_row(i)
    certify_trim()
    certify_spectrum()
    print(f"Certified one-wave uniqueness for kR <= {RADIUS}.", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--row", type=int, choices=range(len(TABLE)))
    mode.add_argument("--trim", action="store_true")
    mode.add_argument("--spectrum", action="store_true")
    parser.add_argument("--replay-outer", action="store_true",
                        help="also replay the already proved 2.30 and 2.27 coarse enclosures")
    parser.add_argument("--strip", type=int)
    args = parser.parse_args()
    if args.replay_outer:
        outer.certify()
        outer.rectangle()
    if args.trim:
        walls.wall.verify_constants()
        certify_trim()
    elif args.spectrum:
        certify_spectrum()
    elif args.row is None:
        if args.strip is not None:
            parser.error("--strip requires --row")
        certify()
    else:
        walls.wall.verify_constants()
        certify_row(args.row, args.strip)
