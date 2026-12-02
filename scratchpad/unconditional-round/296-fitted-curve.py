"""Check the two-mode comparison on the 2.30 axial slab."""

import json
import sys
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import pairwise
from pathlib import Path

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
previous = import_module("291-fitted-curve")
wall = previous.wall
RADIUS = F(23, 10)
LEFT, RIGHT = F(-37763, 8192), F(50063, 8192)
wall.guard.configure()
PREVIOUS_CUTS = tuple(previous.cuts())
KNOTS = tuple(sorted({
    LEFT, RIGHT, *previous.KNOTS, F(-35, 8), F(-17, 4),
    F(-4), F(-15, 4), F(-7, 2), F(11, 2),
}))
coefficients = json.loads((directory / "296-coefficients.json").read_text())
HEIGHT, SLOPE, *SECOND = (F(n, 8192) for n in coefficients)


def base_graph(x):
    if previous.LEFT <= x < previous.RIGHT:
        return previous.graph(x)
    tip = previous.LEFT if x < previous.LEFT else previous.RIGHT
    y, slope, _ = previous.graph(tip)
    end_panel = PREVIOUS_CUTS[:2] if x < previous.LEFT else PREVIOUS_CUTS[-2:]
    probe = sum(end_panel) / 2
    curvature = previous.graph(probe)[2]
    dx = x - tip
    return y + slope * dx + curvature * dx**2 / 2, slope + curvature * dx, curvature


@cache
def graph(x):
    y, slope, curvature = base_graph(x)
    y += HEIGHT + SLOPE * (x - LEFT)
    slope += SLOPE
    for (l, r), c in zip(pairwise(KNOTS), SECOND, strict=True):
        a, b = max(0, x - l), max(0, x - r)
        y += c * (a * a - b * b) / 2
        slope += c * (a - b)
        if l <= x < r:
            curvature += c
    return y, slope, curvature


def cuts():
    return [LEFT, *PREVIOUS_CUTS, RIGHT]


def facets():
    wall.guard.configure()
    nodes = cuts()
    assert len(nodes) == 109 and set(KNOTS) <= set(nodes)
    for left, right in pairwise(nodes):
        midpoint = (left + right) / 2
        height, slope, curvature = graph(midpoint)
        assert curvature <= 0
        ends = (left, right)
        for x in ends:
            dx = x - midpoint
            assert graph(x)[:2] == (
                height + slope * dx + curvature * dx**2 / 2,
                slope + curvature * dx,
            )
        slopes = [graph(x)[1] for x in ends]
        # The quadratic is concave, so its minimum is attained at an endpoint.
        cap = min(graph(x)[0] for x in ends) - max(s * x for s in slopes for x in ends)
        assert cap > 0 and cap**2 > RADIUS**2 * (1 + max(s * s for s in slopes))
    rows = [(-1, 0, -LEFT), (1, 0, RIGHT)]
    rows.extend((u, v, wall.WIDE * c) for u, v, c in wall.guard.ORIGINAL_ROWS())
    eighths = range((8 * LEFT).__ceil__(), (8 * RIGHT).__floor__() + 1)
    for x in sorted(set(nodes) | {F(i, 8) for i in eighths}):
        height, slope, _ = graph(x)
        rows.append((-slope, 1, height - slope * x))
    assert all(c > 0 and c**2 > RADIUS**2 * (u * u + v * v) for u, v, c in rows)
    return rows


if __name__ == "__main__":
    bounds, cells = wall.guard.roof.poly.spectrum.count(
        facets(), F(1, 32), F(4097, 4096)
    )
    print(f"Parity bounds {bounds} through 4097/4096 on {cells} upper cells.")
    assert bounds == [2, 0] and cells == 29829
