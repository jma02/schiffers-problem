"""A compact inward correction of the rear wall at scaled radius 57/25."""

import sys
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import pairwise
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
base = import_module("271-inward-curve")
KNOTS = tuple(map(F, ("-5/2", "-19/8", "-2", "-13/8")))
widths = tuple(r-l for l, r in pairwise(KNOTS))
u, v, w = widths
weight = F(3, 32)
middle = weight*u*(u+2*v+w)/(v*(v+w))
SECOND = (-weight, middle, -(middle*v-weight*u)/w)


@cache
def correction(x):
    height = slope = curvature = F(0)
    for (l, r), second in zip(pairwise(KNOTS), SECOND, strict=True):
        a, b = max(x-l, F(0)), max(x-r, F(0))
        height += second*(a*a-b*b)/2
        slope += second*(a-b)
        if l <= x < r:
            curvature = second
    return height, slope, curvature


@cache
def graph(x):
    return tuple(a+b for a,b in zip(base.graph(x), correction(x), strict=True))


def geometry():
    base.shifted.guard.configure()
    cuts = base.cuts()
    assert set(KNOTS) <= set(cuts) and cuts[52] == F(1, 2)
    assert correction(KNOTS[0])[:2] == correction(KNOTS[-1])[:2] == (0, 0)
    minimum = F(0)
    for l, r in pairwise(cuts[:53]):
        m = (l+r)/2
        y, s, c = graph(m)
        assert c <= 0
        for t in (l, r):
            assert graph(t)[:2] == (y + s*(t-m) + c*(t-m)**2/2, s+c*(t-m))
        _, b, a = correction(m)
        extrema = [l, r]
        if a and l < m-b/a < r:
            extrema.append(m-b/a)
        assert max(correction(t)[0] for t in extrema) <= 0
        minimum = min(minimum, *(correction(t)[0] for t in extrema))
        intercept = min(graph(t)[0] for t in (l,r)) - max(graph(t)[1]*x for t in (l,r) for x in (l,r))
        assert intercept > 0 and intercept**2 > F(57,25)**2*(1+max(graph(t)[1]**2 for t in (l,r)))
    return minimum


if __name__ == "__main__":
    print("Minimum correction", geometry(), "over 52 rear panels")
