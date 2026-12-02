"""Verify the two-candidate bound at native electrical radius 2.34."""

from argparse import ArgumentParser
from fractions import Fraction
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
previous = import_module("196-beveled-list")
walls = import_module("182-real-jets")
ORIGINAL_POLYGON_RADIUS = Fraction(467, 200)
RADIUS = Fraction(117, 50)
CAP_INCREASE = {9: 3 / 8, 11: 1 / 16, 12: 1 / 32}
FACETS = [(x, y, cap + CAP_INCREASE.get(i, 0))
          for i, (x, y, cap) in enumerate(previous.FACETS)]


def certify_row(i, radius):
    earlier = radius == ORIGINAL_POLYGON_RADIUS
    facets = previous.FACETS if earlier else FACETS
    facet = facets[i]
    guards = previous.grid.reflected(facets[:i])
    real_energy = i in (11, 12) if earlier else i < 4 or i >= 9
    if real_energy:
        walls.certify_annulus(
            radius, facet, guards=guards, limit=13, ranked="square"
        )
    else:
        jets = previous.jets
        multipliers = tuple(sorted(set(jets.LAM) | {9, 11, 14, 18, 28, 36, 64}))
        jets.certify_annulus(
            radius, facet, guards=guards, max_depth=13,
            box_limit=250000, multipliers=multipliers
        )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--radius", type=Fraction, default=RADIUS,
                        choices=(ORIGINAL_POLYGON_RADIUS, RADIUS))
    parser.add_argument("--row", type=int, choices=range(len(previous.FACETS)))
    args = parser.parse_args()
    walls.wall.verify_constants()
    if args.row is None:
        assert previous.far.certify_far_guard(args.radius)
        for i in range(len(previous.FACETS)):
            certify_row(i, args.radius)
        if args.radius == ORIGINAL_POLYGON_RADIUS:
            previous.certify_spectrum(12)
        else:
            polygon = previous.grid.reflected([FACETS[i] for i in previous.FINAL])
            count, cells = previous.grid.cut_count(polygon, Fraction(1, 12))
            assert count <= 5 and cells == 15226
            print(f"{cells} cut cells of width 1/12 give at most {count} modes through one.")
        print(f"At most two matching obstacles for kR <= {args.radius}.")
    else:
        certify_row(args.row, args.radius)
