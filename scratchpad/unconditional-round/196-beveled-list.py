"""At most two sound-soft candidates for a planar native disk of kR <= 2.33."""

from argparse import ArgumentParser
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
previous = import_module("186-list-two")
far = import_module("184-radial-curvature")
jets, grid = previous.jets, previous.grid
RADIUS = F(233, 100)
FACETS = [
    (1, 0, 61/8), (-3/8, 1, 41/8), (0, 1, 39/8), (1/4, 1, 83/16),
    (-3/16, 1, 75/16), (1/8, 1, 79/16), (-3/8, 1, 79/16),
    (-5/8, 1, 47/8), (-1, 1, 61/8), (-1, 0, 55/8),
    (0, 1, 77/16), (-3/16, 1, 73/16), (1/8, 1, 77/16),
    (-3/8, 1, 77/16), (-13/16, 1, 103/16), (-1, 1, 57/8),
    (-3/2, 1, 77/8),
]
FINAL = [0, 3, 11, 12, 13, 15, 16]


def certify_spectrum(mesh):
    counts = {12: 15174, 16: 26790}
    polygon = grid.reflected([FACETS[i] for i in FINAL])
    count, cells = grid.cut_count(polygon, F(1, mesh))
    assert count <= 5 and cells == counts[mesh]
    print(f"{cells} cut cells at spacing 1/{mesh} give at most {count} modes through one.")


def certify(mesh=12):
    previous.walls.wall.verify_constants()
    assert far.certify_far_guard(RADIUS)
    multipliers = tuple(sorted(set(jets.LAM) | set(map(F, (9, 11, 14, 18, 28, 36, 64)))))
    for i, facet in enumerate(FACETS):
        guards = grid.reflected(FACETS[:i])
        jets.certify_annulus(RADIUS, facet, guards=guards, max_depth=13,
                             box_limit=250000, multipliers=multipliers)
    certify_spectrum(mesh)
    print(f"At most two matching obstacles for kR <= {RADIUS}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", type=int, choices=(12, 16), default=12,
                        help="reciprocal of the spectral grid spacing")
    certify(parser.parse_args().mesh)
