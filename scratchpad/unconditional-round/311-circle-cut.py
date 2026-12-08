"""Certify that a three-mode chamber in Q meets the centered reporting circle."""

from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
enclosure = import_module("231-list-two")
cut = import_module("178-cut-cells")
erosion = import_module("201-erosion")


def main():
    # The incident direction is +x. Each upper row a*x+b*y <= c is also
    # imposed with -b; axial rows occur once. Count the full perforated
    # polygon, including cells on both sides of the incident axis.
    facets = cut.reflected(enclosure.FACETS)
    assert all(b >= 0 for _, b, _ in enclosure.FACETS)
    assert all(a != 0 for a, _, _ in facets)  # horizontal strip sweep
    vertices = enclosure.spectrum.fitted.polygon_vertices(facets)
    assert vertices and all(abs(x) < 9 and abs(y) < 9 for x, y in vertices)
    erosion.FACETS = facets

    # The strip sweep rounds polygon extents outward and removed disk
    # chords inward. Its [-9,9]^2 search covers Q by the vertex check.
    mesh = F(1, 9)
    for radius in (F(23, 10), F(119, 50)):
        moments = erosion.erosion_moments(radius, F(0), F(0), mesh)
        count, cells = erosion.grid.count_moments(moments, mesh)
        assert count <= 2, f"could not exclude a third mode at radius {radius}"
        print(f"radius {radius}, mesh {mesh}, {cells} cells, "
              f"Dirichlet count through one <= {count}")


if __name__ == "__main__":
    main()
