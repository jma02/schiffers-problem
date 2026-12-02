"""Certify one-wave uniqueness for planar obstacles with kR <= 213/100."""

from fractions import Fraction as F
from importlib import util
from pathlib import Path

spec = util.spec_from_file_location("radius_hexagon", Path(__file__).with_name("179-radius.py"))
hexagon = util.module_from_spec(spec)
spec.loader.exec_module(hexagon)

RADIUS = F(213, 100)
FACETS = hexagon.FACETS
jets = hexagon.jets


def certify():
    hexagon.certify(radius=RADIUS, far_limit=F(96572, 100000))


if __name__ == "__main__":
    certify()
