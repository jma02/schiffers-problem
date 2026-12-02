"""Certify spectral room for the joined, axially clipped comparison at 2.28."""

import sys
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path
from math import ceil, floor

sys.path.insert(0, str(Path(__file__).resolve().parent))
front = import_module("279-forward-curve")
rear = import_module("280-rear-curve")
axial = import_module("278-axial-caps")
wall = front.wall
A = F(57, 25)
JOIN = F(1, 2)
LEFT = -axial.axial.SIDE_CAP[-1]
RIGHT = axial.axial.SIDE_CAP[1] + axial.RIGHT[A]
THRESHOLD = F(2009, 2000)
DISK = F(17, 5)
NEIGHBORHOOD = F(3, 400)


def graph(x):
    return rear.graph(x) if x < JOIN else front.graph(x)


def rows(lift=F(0), right=RIGHT, tangent_grid=8):
    assert tangent_grid > 0 and RIGHT <= right <= axial.axial.SIDE_CAP[1] + axial.RIGHT[axial.HIGH]
    wall.guard.configure()
    fitted = wall.guard.previous.fitted_spline()
    assert tuple(fitted) == (wall.guard.roof.HEIGHTS, wall.guard.roof.SLOPES, wall.guard.roof.SECOND)
    front.graph.cache_clear()
    rear.graph.cache_clear()
    knots = set(front.cuts()) | set(front.base.cuts()) | set(rear.KNOTS)
    cuts = sorted({LEFT, right, *(x for x in knots if LEFT < x < right)})
    assert LEFT == -F(37635, 8192) and RIGHT == F(48527, 8192) and JOIN in cuts
    assert rear.graph(JOIN)[:2] == front.graph(JOIN)[:2]
    for l, r in pairwise(cuts):
        x = (l + r) / 2
        y, slope, second = graph(x)
        assert second <= 0
        for t in (l, r):
            dx = t - x
            assert graph(t)[:2] == (y + slope * dx + second * dx**2 / 2, slope + second * dx)
            assert graph(t)[0] + lift > 0

    facets = [(-1, 0, -LEFT), (1, 0, right)]
    facets.extend((u, v, wall.WIDE * c) for u, v, c in wall.guard.ORIGINAL_ROWS())
    interior_grid = range(ceil(LEFT * tangent_grid), floor(right * tangent_grid) + 1)
    nodes = sorted({*cuts, *(F(j, tangent_grid) for j in interior_grid)})
    for x in nodes:
        y, slope, _ = graph(x)
        facets.append((-slope, 1, y - x * slope + lift))

    for u, v, c in facets:
        assert c > 0 and c**2 > DISK**2 * (u**2 + v**2)
    return facets


def check(lift, threshold, mesh, expected):
    counts, cells = wall.guard.roof.poly.spectrum.count(rows(lift), F(1, mesh), threshold)
    print(f"Lift {lift}, threshold {threshold}, mesh 1/{mesh}, {cells} upper cells, parity bounds {counts}.", flush=True)
    assert (counts, cells) == ([2, 0], expected)


if __name__ == "__main__":
    assert (1 + NEIGHBORHOOD / DISK)**2 < THRESHOLD
    check(F(0), THRESHOLD, 32, 30104)
    check(F(1, 128), F(1), 32, 30185)
