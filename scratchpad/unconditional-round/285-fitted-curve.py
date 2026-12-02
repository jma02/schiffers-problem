"""Check a rational, concave wall for the native radius 457/200."""

import sys
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import pairwise
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
base = import_module("281-joined-spectrum")
wall = base.wall
RADIUS = F(457, 200)
KNOTS = tuple(
    map(
        F,
        (
            "-37635/8192",
            "-13/4",
            "-23/8",
            "-21/8",
            "-5/2",
            "-19/8",
            "-2",
            "-13/8",
            "-11/8",
            "-9/8",
            "-7/8",
            "-5/8",
            "-3/8",
            "-1/8",
            "1/8",
            "3/8",
            "5/8",
            "7/8",
            "9/8",
            "11/8",
            "13/8",
            "15/8",
            "17/8",
            "19/8",
            "21/8",
            "3",
            "27/8",
            "15/4",
            "17/4",
            "19/4",
            "21/4",
            "45/8",
            "735/128",
            "49295/8192",
        ),
    )
)
SECOND = tuple(
    F(v, 8192)
    for v in (
        -87,
        0,
        0,
        0,
        -292,
        -14,
        381,
        114,
        340,
        369,
        362,
        -595,
        93,
        -66,
        -33,
        -48,
        321,
        23,
        5,
        -182,
        -250,
        -501,
        -26,
        66,
        0,
        0,
        0,
        -66,
        -33,
        29,
        45,
        369,
        0,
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


def cuts():
    return [x for x in base.front.cuts() if KNOTS[0] <= x <= KNOTS[-1]]


def facets():
    wall.guard.configure()
    xx = cuts()
    assert len(xx) == 106 and set(KNOTS) <= set(xx)
    assert (
        xx[0] == base.LEFT
        and xx[-1] == base.axial.axial.SIDE_CAP[1] + base.axial.RIGHT[base.axial.HIGH]
    )
    for l, r in pairwise(xx):
        m = (l + r) / 2
        y, s, c = graph(m)
        assert c <= 0
        assert all(
            graph(t)[:2] == (y + s * (t - m) + c * (t - m) ** 2 / 2, s + c * (t - m))
            for t in (l, r)
        )
        slopes = [graph(t)[1] for t in (l, r)]
        cap = min(graph(t)[0] for t in (l, r)) - max(
            z * t for z in slopes for t in (l, r)
        )
        assert cap > 0 and cap**2 > RADIUS**2 * (1 + max(z * z for z in slopes))
    rows = [(-1, 0, -xx[0]), (1, 0, xx[-1])]
    rows.extend((u, v, wall.WIDE * c) for u, v, c in wall.guard.ORIGINAL_ROWS())
    for x in sorted(
        {*xx, *(F(j, 8) for j in range(-38, 52) if xx[0] < F(j, 8) < xx[-1])}
    ):
        y, s, _ = graph(x)
        rows.append((-s, 1, y - s * x))
    assert all(c > 0 and c * c > RADIUS**2 * (u * u + v * v) for u, v, c in rows)
    return rows


if __name__ == "__main__":
    counts, cells = wall.guard.roof.poly.spectrum.count(facets(), F(1, 32))
    print(f"Parity bounds {counts} on {cells} upper cells.")
    assert counts == [2, 0]
