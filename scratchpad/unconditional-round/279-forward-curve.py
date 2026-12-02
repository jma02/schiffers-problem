"""A concave rational forward comparison through x_R+3/8 at native radius 2.28."""

from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import pairwise
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
base = import_module("271-inward-curve")
wall = base.shifted
ORIGINAL_CUTS = wall.shifted_cuts
RADIUS = F(57, 25)
RIGHT = F(49807, 8192)
NODES = (
    *map(
        F,
        (
            "1/2",
            "7/8",
            "9/8",
            "11/8",
            "3/2",
            "13/8",
            "7/4",
            "15/8",
            "2",
            "17/8",
            "9/4",
            "5/2",
            "11/4",
            "3",
            "27/8",
            "15/4",
            "17/4",
            "19/4",
            "5",
            "21/4",
            "11/2",
            "45/8",
            "183/32",
            "735/128",
            "48783/8192",
        ),
    ),
    RIGHT,
)
SECOND = tuple(
    F(v, 8192)
    for v in (
        174,
        111,
        -123,
        -279,
        -294,
        -510,
        -10,
        -188,
        -910,
        0,
        102,
        -30,
        23,
        201,
        385,
        728,
        204,
        180,
        1228,
        1343,
        614,
        0,
        0,
        -11681,
        -44449,
    )
)
SEGMENTS = tuple(zip(pairwise(NODES), SECOND, strict=True))


@cache
def graph(x):
    y, slope, curvature = base.graph(x)
    for (l, r), c in SEGMENTS:
        a = max(F(0), x - l)
        b = max(F(0), x - r)
        y += c * (a * a - b * b) / 2
        slope += c * (a - b)
        if l <= x < r:
            curvature += c
    return y, slope, curvature


def cuts():
    old = ORIGINAL_CUTS()
    return sorted({*old, *NODES, *(old[-1] + F(k, 16) for k in range(1, 5))})


def geometry():
    wall.guard.configure()
    grid = cuts()
    assert len(grid) == 107 and grid[-1] == RIGHT
    assert grid[52] == NODES[0] == F(1, 2)
    assert graph(grid[52])[:2] == base.graph(grid[52])[:2]
    for l, r in pairwise(grid):
        m = (l + r) / 2
        y, g, c = graph(m)
        assert c <= 0 and all(
            graph(t)[:2] == (y + g * (t - m) + c * (t - m) ** 2 / 2, g + c * (t - m))
            for t in (l, r)
        )
        lower = min(graph(t)[0] for t in (l, r)) - max(
            graph(t)[1] * x for t in (l, r) for x in (l, r)
        )
        assert lower > 0 and lower**2 > RADIUS**2 * (
            1 + max(graph(t)[1] ** 2 for t in (l, r))
        )


if __name__ == "__main__":
    geometry()
    print(
        "106 concave rational panels meet with common tangents; all tangent supports clear radius 57/25."
    )
