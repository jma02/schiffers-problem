"""Certify one-plane uniqueness for kR <= 197/100 using ten support lines."""

from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

RADIUS = F(197, 100)
# All entries are dyadic, as required by the interval box geometry.
FACETS = [
    (-3 / 4, 1, 63 / 16),
    (-1 / 2, 1, 13 / 4),
    (-1 / 4, 1, 201 / 64),
    (15 / 32, 1, 319 / 64),
    (-5 / 8, 1, 225 / 64),
]
TAIL_RADII = tuple(F(x, 8) for x in range(20, 33)) + tuple(map(F, (6, 8, 12, 16)))


if __name__ == "__main__":
    path = Path(__file__).with_name("165-wall-support.py")
    spec = spec_from_file_location("wall_support", path)
    wall_support = module_from_spec(spec)
    spec.loader.exec_module(wall_support)
    wall_support.certify(
        RADIUS, FACETS, mesh=F(1, 16), far_limit=F(89176, 100000), tail_radii=TAIL_RADII
    )
