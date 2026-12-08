"""Exact constants for the opposite-cap monopole and 600-mode tests."""

from fractions import Fraction as F
from importlib import import_module
from itertools import combinations
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
trace = import_module("162-trace")


def check_polygon():
    base = [
        (1, 0, F(255, 32)), (F(1, 4), 1, F(85, 16)),
        (F(-3, 16), 1, F(77, 16)), (F(1, 8), 1, F(5)),
        (F(-3, 8), 1, F(161, 32)), (-1, 1, F(231, 32)),
        (F(-3, 2), 1, F(153, 16)),
    ]
    facets = [
        (a, sign * b, c * F(257, 256) + (F(1, 32) if i in (2, 4) else 0))
        for i, (a, b, c) in enumerate(base) for sign in (1, -1)
    ]
    vertices = []
    for (a, b, c), (d, e, f) in combinations(facets, 2):
        det = a * e - b * d
        if det:
            x, y = (c * e - b * f) / det, (a * f - c * d) / det
            if all(p * x + q * y <= h for p, q, h in facets):
                vertices.append((x, y))
    assert max(x * x + y * y for x, y in vertices) == F(80647480225, 1073741824) < 81


def check_projection():
    eps = F(1, 200000)
    assert (1 - F(1, 25)) / 18 > F(1, 20)
    assert F(26, 25) < F(21, 20)**2
    assert 20 * 2 / (1 - eps) < 41
    assert 41 * F(21, 20) + 3 < 47
    assert 18 * 41 + (18 + 47 * eps) * 47 < 40**2
    assert 18 + 94 * eps < 6 * F(314, 100)
    # sqrt(eps) < 9/4000.
    assert eps < F(9, 4000)**2
    assert 12 * (47 * eps + 40 * F(9, 4000)) < F(6, 5)


def check_band(b=F(119, 50)):
    r = F(5, 2)
    assert b <= F(119, 50)
    boxes = trace.bessel_rows(b, 1)
    assert trace.j_interval(0, b)[0] > F(1, 100)
    assert trace.j_interval(1, b)[0] > F(2, 5)
    assert all(trace.abs2_bounds(row)[1] < 1 for row in boxes[:2])
    assert trace.abs2_bounds(boxes[0])[0] > F(1, 4)
    assert 2 - 2 * b**2 / (12 - b**2) > F(1, 10)
    assert 500 * F(7, 11) - 100 * b > F(1, 10)
    assert 500 * F(7, 11) + 1 - F(5, 2) * b > F(1, 10)
    first = (b / 2)**8 / factorial(7)
    ratio = b / 16
    assert 15 * 4 + 2 * (3 * first)**2 / (1 - ratio**2) < 64
    assert 10 * 501 * 8 + 1 < 50000
    q = b / r
    assert 50000**2 * 18 * q**(2 * 601) / (1 - q**2) < F(1, 400000)**2


if __name__ == "__main__":
    check_polygon()
    check_projection()
    check_band()
    print("Two cap bands, monopole residual >1/200000, high tail <1/400000 beyond order 600.")
