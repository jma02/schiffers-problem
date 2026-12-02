"""Second rational curvature correction for the comparison at kR=229/100."""

import sys
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
previous = import_module("285-fitted-curve")
base = previous.base
wall = previous.wall
RADIUS = F(229, 100)
KNOTS = previous.KNOTS
SECOND = tuple(
    a + F(b, 8192)
    for a, b in zip(
        previous.SECOND,
        (
            -7,
            0,
            0,
            0,
            -145,
            12,
            -8,
            -26,
            140,
            206,
            235,
            -51,
            -362,
            -28,
            7,
            67,
            -197,
            216,
            -19,
            42,
            -35,
            -93,
            -91,
            67,
            0,
            0,
            0,
            -13,
            38,
            -8,
            -12,
            451,
            0,
        ),
        strict=True,
    )
)


@cache
def graph(x):
    y, slope, curvature = base.graph(x)
    for (l, r), c in zip(pairwise(KNOTS), SECOND, strict=True):
        a, b = max(F(0), x - l), max(F(0), x - r)
        y += c * (a * a - b * b) / 2
        slope += c * (a - b)
        if l <= x < r:
            curvature += c
    return y, slope, curvature


cuts = previous.cuts


def facets():
    with patch.multiple(previous, graph=graph, RADIUS=RADIUS):
        return previous.facets()


if __name__ == "__main__":
    counts, cells = wall.guard.roof.poly.spectrum.count(facets(), F(1, 32))
    print(f"Parity bounds {counts} on {cells} upper cells.")
    assert counts == [2, 0] and cells == 30331
