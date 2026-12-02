"""Check the exact geometry of an inward C1 candidate over the shifted comparison."""

import sys
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
shifted = import_module("265-shifted-roof")
BASE_GRAPH = shifted.graph
NODES = tuple(map(F, ("3/2", "7/4", "2", "9/4", "5/2", "23/8", "13/4", "15/4", "17/4")))
SECOND = tuple(
    map(F, ("-1/32", "-7/64", "0", "3/64", "11/128", "251/5760", "0", "-193/3840"))
)
TIP = (F(45, 8), F(183, 32))
PIECES = (
    *((a, b, c) for (a, b), c in zip(pairwise(NODES), SECOND, strict=True)),
    (*TIP, -F(1, 8)),
)


def correction(x):
    y = s = c = F(0)
    for l, r, second in PIECES:
        left = max(x - l, F(0))
        right = max(x - r, F(0))
        y += second * (left**2 - right**2) / 2
        s += second * (left - right)
        if l <= x < r:
            c = second
    return y, s, c


def graph(x):
    return tuple(v + w for v, w in zip(BASE_GRAPH(x), correction(x), strict=True))


def cuts():
    return sorted({*shifted.shifted_cuts(), *NODES, *TIP})


def geometry():
    shifted.guard.configure()
    xx = cuts()
    radius = F(227, 100)
    assert correction(NODES[0])[:2] == correction(NODES[-1])[:2] == (0, 0)
    minimum = F(0)
    separation = None
    for l, r in pairwise(xx):
        m = (l + r) / 2
        y, sl, cv = graph(m)
        assert cv <= 0
        _, b, c = correction(m)
        points = [l, r]
        if c and l < m - b / c < r:
            points.append(m - b / c)
        vals = [correction(t)[0] for t in points]
        assert max(vals) <= 0
        minimum = min(minimum, *vals)
        for t in (l, r):
            d = t - m
            assert graph(t)[:2] == (y + sl * d + cv * d * d / 2, sl + cv * d)
        slopes = [graph(t)[1] for t in (l, r)]
        lower = min(graph(t)[0] for t in (l, r)) - max(
            s * t for s in slopes for t in (l, r)
        )
        margin = lower**2 / (1 + max(abs(s) for s in slopes) ** 2)
        assert lower > 0 and margin > radius**2
        separation = margin if separation is None else min(margin, separation)
    return minimum, separation, len(xx) - 1


if __name__ == "__main__":
    low, dist, panels = geometry()
    print(
        "Panels",
        panels,
        "minimum correction",
        low,
        "minimum squared tangent distance bound",
        dist,
    )
