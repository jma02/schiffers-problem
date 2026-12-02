"""Bound the spectrum of the full-left comparison at the extended forward caps."""

from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
curve = import_module("279-forward-curve")
wall = curve.wall
spectral = wall.guard.roof.poly.spectrum


def check(right, expected_cells):
    curve.geometry()
    coarse = wall.guard.ORIGINAL_ROWS()
    left = -wall.WIDE * coarse[0][2]
    nodes = sorted(
        {
            left,
            right,
            *(x for x in curve.cuts() if left <= x <= right),
            *(F(j, 8) for j in range(-40, 50) if left <= F(j, 8) <= right),
        }
    )
    rows = [(-1, 0, -left), (1, 0, right)]
    rows.extend((a, b, wall.WIDE * c) for a, b, c in coarse)
    for l, r in pairwise(nodes):
        x = (l + r) / 2
        y, slope, second = curve.graph(x)
        assert second <= 0
        for z in (l, r):
            d = z - x
            assert curve.graph(z)[:2] == (
                y + slope * d + second * d * d / 2,
                slope + second * d,
            )
    for x in nodes:
        y, slope, _ = curve.graph(x)
        rows.append((-slope, 1, y - x * slope))
    counts, cells = spectral.count(rows, F(1, 32))
    assert counts == [2, 0] and cells == expected_cells
    print(
        f"Right cap {right}, {cells} upper cells, even and odd counts bounded by {counts}."
    )


if __name__ == "__main__":
    check(curve.RIGHT, 30542)
    check(curve.RIGHT - F(1, 16), 30432)
