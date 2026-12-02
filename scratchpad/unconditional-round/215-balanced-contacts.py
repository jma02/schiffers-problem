"""Certify that one or two nearby contact points can be enclosed with the native disk."""

from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
known = import_module("204-face-cones")
vertices = known.spectrum.fitted.polygon_vertices
NATIVE = F(227, 100)
NATIVE_BUFFER = F(228, 100)
CLUSTER = F(1, 64)
CLIP = (1.0, 1.0, 9.25)


def translated_copies():
    """At each guard vertex find a rational translation containing both closed disks."""
    polygon = [tuple(map(F, row)) for row in known.grid.reflected([*known.FACETS, known.TRIM])]
    guards = [*known.OUTER, CLIP, (CLIP[0], -CLIP[1], CLIP[2])]
    corners = vertices(guards)
    for qx, qy in corners:
        restrictions = []
        for x, y, cap in polygon:
            length = known.walls.trace.usqrt(x*x + y*y)
            demand = max(NATIVE_BUFFER * length, qx*x + qy*y + CLUSTER * length)
            restrictions.append((-x, -y, cap - demand))
        choices = vertices(restrictions)
        # Their centroid is a strict feasible rational witness for this vertex.
        tx = sum(x for x, _ in choices) / len(choices)
        ty = sum(y for _, y in choices) / len(choices)
        assert all(x*tx + y*ty < cap for x, y, cap in restrictions)
    print(f"{len(corners)} vertices admit all required translations; "
          f"native buffer {NATIVE_BUFFER}, cluster radius {CLUSTER}.")


if __name__ == "__main__":
    known.walls.wall.verify_constants()
    translated_copies()
    known.walls.certify_annulus(NATIVE, CLIP, guards=known.OUTER, ranked="square")
    known.certify_spectrum()
