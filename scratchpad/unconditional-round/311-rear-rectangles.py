"""Certify a uniform Dirichlet gap for 28 rectangular rear-cap enclosures."""

from fractions import Fraction as F
from importlib import import_module
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
contacts = import_module("219-opposite-supports")
enclosure = import_module("231-list-two")

HEIGHT = 3
PRECISION = 10**6
PI_LOWER = F(314159, 100000)
PADDING = F(1001, 1000)


def rectangle_bound(axis, facets, vertices):
    a, b = axis
    norm_squared = a * a + b * b
    # Normal and tangent coordinates are scaled by sqrt(norm_squared).
    # The rear face is -a*x-b*y = t*sqrt(norm_squared).
    rounded = F(isqrt(HEIGHT**2 * norm_squared * PRECISION**2), PRECISION)
    assert rounded**2 <= HEIGHT**2 * norm_squared < (rounded + F(1, PRECISION))**2
    cut = (a, b, -rounded)
    cap = contacts.grid.clip(vertices, *cut)
    # Cross-check edge clipping by a separate half-plane intersection algorithm.
    assert set(cap) == set(contacts.fitted.polygon_vertices(facets + [cut]))

    normal = [-a * x - b * y for x, y in cap]
    tangent = [b * x - a * y for x, y in cap]
    height = max(normal) - rounded
    width = max(tangent) - min(tangent)
    assert min(normal) == rounded and min(height, width) > 0
    return PI_LOWER**2 * norm_squared * (1 / height**2 + 1 / width**2)


def main():
    facets = contacts.grid.reflected(enclosure.FACETS)
    vertices = contacts.fitted.polygon_vertices(facets)
    assert len(set(contacts.AXES)) == 28
    bounds = {axis: rectangle_bound(axis, facets, vertices) for axis in contacts.AXES}
    assert all(value > F(1011, 1000) for value in bounds.values())
    # Stretch the height away from the cut, and the width about its midpoint.
    # Every nonempty padded rectangle then has an open top strip outside Q.
    assert PADDING > 1
    assert all(value / PADDING**2 > F(1008, 1000) for value in bounds.values())
    ranked = sorted(bounds, key=bounds.get)
    assert ranked[0] == (1, 0)
    assert set(ranked[1:3]) == {(4, 1), (4, -1)}
    for axis in ranked[:3]:
        value = bounds[axis]
        print(f"axis {axis}, rational spectral lower bound {value} ({float(value):.8f})")
    print("All 28 rear rectangles have first Dirichlet eigenvalue > 1011/1000 for t >= 3, whenever nonempty.")
    print("With height and width padded by 1001/1000, the uniform lower bound exceeds 1008/1000.")


if __name__ == "__main__":
    main()
