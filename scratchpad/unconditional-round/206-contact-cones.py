"""Test the seven facets of a dilating polygon at native electrical radius 2.35."""

from argparse import ArgumentParser
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
native = import_module("206-native")
walls = native.walls
RADIUS = F(47, 20)
FACETS = [
    (1, 0, 125 / 16),
    (1 / 4, 1, 85 / 16),
    (-3 / 16, 1, 153 / 32),
    (1 / 8, 1, 159 / 32),
    (-3 / 8, 1, 79 / 16),
    (-1, 1, 233 / 32),
    (-3 / 2, 1, 157 / 16),
]
PAD = 2**-20
AXIAL_CUTS = [None, *(i / 8 for i in range(17)), 3, 4, 5, 6, 7, 8, 9, 10, 12, 16, None]


def certify_facet(i, strip=None):
    nx, ny, cap = FACETS[i]
    # The active facet at the first enclosing dilation maximizes v.X/b.
    # Relax the closed cone strictly before using the open-guard interface.
    guards = [(cap * x - c * nx, cap * y - c * ny, PAD)
              for x, y, c in native.previous.grid.reflected(FACETS)
              if (x, y, c) != FACETS[i]]
    if i == 0:
        strips = range(len(AXIAL_CUTS) - 1) if strip is None else [strip]
        for j in strips:
            lower, upper = AXIAL_CUTS[j:j + 2]
            slab = []
            if lower is not None:
                slab.append((0, -1, -lower + PAD))
            if upper is not None:
                slab.append((0, 1, upper + PAD))
            print(f"Forward facet strip {j} of {len(AXIAL_CUTS) - 1}.", flush=True)
            walls.certify_annulus(RADIUS, FACETS[i], guards=guards + slab,
                                  limit=13, ranked="square")
    else:
        walls.certify_annulus(RADIUS, FACETS[i], guards=guards, limit=13, ranked="square")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--row", type=int, choices=range(len(FACETS)))
    parser.add_argument("--strip", type=int, choices=range(len(AXIAL_CUTS) - 1))
    args = parser.parse_args()
    if args.strip is not None and args.row != 0:
        parser.error("--strip applies to --row 0")
    walls.wall.verify_constants()
    if args.row is None:
        assert native.previous.far.certify_far_guard(RADIUS)
        for i in range(len(FACETS)):
            certify_facet(i)
        polygon = native.previous.grid.reflected(FACETS)
        count, cells = native.previous.grid.cut_count(polygon, F(1, 14))
        assert count <= 5 and cells == 21718
        print(f"{cells} cut cells at h=1/14, at most {count} modes through one.")
        print(f"At most two matching obstacles for kR <= {RADIUS}.")
    else:
        certify_facet(args.row, args.strip)
