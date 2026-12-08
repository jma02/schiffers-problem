"""Check the two axial thresholds for a chamber outside the subcritical guard."""

import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
circle = import_module("311-circle-cut")
proposal = import_module("315-list-two")
SCALE, RADIUS, MESH = F(33, 32), F(119, 50), F(1, 9)


def verify():
    upper = [(u, v, SCALE * height) for u, v, height in proposal.proposed_facets()]
    facets = circle.cut.reflected(upper)
    assert all(u != 0 for u, _, _ in facets)
    vertices = circle.enclosure.spectrum.fitted.polygon_vertices(facets)
    assert vertices and all(abs(x) < 9 and abs(y) < 9 for x, y in vertices)
    for additions, expected in [
        ([], (3, 8492)),
        ([(-1, 0, F(23, 4))], (2, 8388)),
        ([(1, 0, F(5))], (1, 6376)),
    ]:
        circle.erosion.FACETS = facets + additions
        moments = circle.erosion.erosion_moments(RADIUS, F(0), F(0), MESH)
        count, cells = circle.erosion.grid.count_moments(moments, MESH)
        assert (count, cells) == expected
        print(f"Extra half-planes {additions}: at most {count} modes on {cells} cells.")


if __name__ == "__main__":
    verify()
