"""Exact fitted graph on the 288 axial slab for native radius 459/200."""

import json
import sys
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import pairwise
from pathlib import Path

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
previous = import_module("287-fitted-curve")
axial = import_module("288-axial-caps")
wall = previous.wall
RADIUS = F(459, 200)
THRESHOLD = F(4097, 4096)
LEFT = -axial.axial.SIDE_CAP[-1]
RIGHT = axial.axial.SIDE_CAP[1] + axial.OFFSETS[RADIUS][1]
KNOTS = (*previous.KNOTS, RIGHT)
HEIGHT, SLOPE, *SECOND = (
    F(n, 8192) for n in json.loads((directory / "291-coefficients.json").read_text())
)


@cache
def graph(x):
    y, slope, curvature = previous.graph(x)
    y += HEIGHT + SLOPE * (x - LEFT)
    slope += SLOPE
    for (left, right), value in zip(pairwise(KNOTS), SECOND, strict=True):
        a, b = max(F(0), x - left), max(F(0), x - right)
        y += value * (a * a - b * b) / 2
        slope += value * (a - b)
        if left <= x < right:
            curvature += value
    return y, slope, curvature


def cuts():
    return sorted(
        {LEFT, RIGHT, *(x for x in previous.base.front.cuts() if LEFT < x < RIGHT)}
    )


def facets():
    wall.guard.configure()
    grid = cuts()
    assert (grid[0], grid[-1]) == (F(-37635, 8192), F(49679, 8192))
    assert len(grid) == 107
    assert set(KNOTS) <= set(grid) and set(previous.cuts()) <= set(grid)
    for left, right in pairwise(grid):
        middle = (left + right) / 2
        height, slope, curvature = graph(middle)
        assert curvature <= 0
        for t in (left, right):
            dx = t - middle
            assert graph(t)[:2] == (
                height + slope * dx + curvature * dx**2 / 2,
                slope + curvature * dx,
            )
        slopes = [graph(t)[1] for t in (left, right)]
        intercept = min(graph(t)[0] for t in (left, right)) - max(
            m * t for m in slopes for t in (left, right)
        )
        assert intercept > 0
        assert intercept**2 > RADIUS**2 * (1 + max(m * m for m in slopes))
    rows = [
        (-1, 0, -LEFT),
        (1, 0, RIGHT),
        *((u, v, wall.WIDE * c) for u, v, c in wall.guard.ORIGINAL_ROWS()),
    ]
    eighths = {F(j, 8) for j in range(-40, 56) if LEFT < F(j, 8) < RIGHT}
    for x in sorted(set(grid) | eighths):
        y, m, _ = graph(x)
        rows.append((-m, 1, y - x * m))
    assert all(c > 0 and c * c > RADIUS**2 * (u * u + v * v) for u, v, c in rows)
    return rows


if __name__ == "__main__":
    assert (1 + F(1, 4096) / RADIUS) ** 2 < THRESHOLD
    bounds, cells = wall.guard.roof.poly.spectrum.count(facets(), F(1, 32), THRESHOLD)
    print(f"Parity bounds {bounds} through {THRESHOLD} on {cells} upper cells.")
    assert bounds == [2, 0] and cells == 30142
