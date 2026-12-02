"""Check geometry and mixed-sign curvature of a zero-integral C1 quadratic bump."""

import sys
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
shifted = import_module("265-shifted-roof")
WIDTH = F(17, 64)
HEIGHT = F(1, 100)
CENTERS = (F(-75, 32), F(-2))


def basis(x, c):
    dx = (x - c) / WIDTH
    ab = abs(dx)
    if ab <= 1:
        return HEIGHT * (1 - dx * dx / 2), -HEIGHT * dx / WIDTH, -HEIGHT / WIDTH**2
    if ab <= 2:
        direction = 1 if dx > 0 else -1
        return (
            HEIGHT * (2 - ab) ** 2 / 2,
            -direction * HEIGHT * (2 - ab) / WIDTH,
            HEIGHT / WIDTH**2,
        )
    return F(0), F(0), F(0)


def shape(x):
    pos = basis(x, CENTERS[0])
    neg = basis(x, CENTERS[1])
    return tuple(a - b for a, b in zip(pos, neg))


def geometry():
    shifted.guard.configure()
    ends = [c + j * WIDTH for c in CENTERS for j in (-2, -1, 0, 1, 2)]
    left, right = min(ends), max(ends)
    nodes = sorted({*ends, *[x for x in shifted.shifted_cuts() if left <= x <= right]})
    net = F(0)
    curv = []
    for a, b in pairwise(nodes):
        m = (a + b) / 2
        y, s, g = shape(m)
        for x in (a, b):
            t = x - m
            assert shape(x)[:2] == (y + s * t + g * t * t / 2, s + g * t)
        net += y * (b - a) + g * (b - a) ** 3 / 24
        curv.append(shifted.graph(m)[2] + g)
    assert net == 0 and max(curv) < 0
    print(
        "limits",
        left,
        right,
        "area",
        net,
        "max second",
        max(curv),
        "knot correction",
        shape(F(-19, 8)),
        flush=True,
    )
    return nodes


def shoulder():
    # A numerical diagnostic on the finite row bank of 258, separate from the interval proof.
    nominal = import_module("258-nominal-minimax")
    pair = nominal.pair
    a = F(227, 100)
    pair.A = a
    pair.setup.cache_clear()
    pair.setup()
    bank = pair.lib.BASE_BANK(a, 0, 1)
    bank = pair.lib.augment(a, tuple(v[:0] for v in bank), nominal.ROWS)

    def roof(x):
        return tuple(v + b for v, b in zip(shifted.graph(x), shape(x)))

    x = F(-29, 16)
    # At this knot the candidate contact comes from the piece immediately on the left.
    _, s, _ = roof(x)
    second = roof(x - F(1, 65536))[2]
    rho = float(-second / (1 + s * s - second))
    with patch.object(pair.spline, "graph", roof):
        pair.location.cache_clear()
        forms = nominal.fit_forms(bank, x)(rho)
        pair.location.cache_clear()
    directions = nominal.directions()
    dots = (directions[:, :, None] * directions[:, None, :]).reshape(-1, 9)
    print(
        "nominal 187 rows",
        x,
        rho,
        nominal.minimize_common(forms, directions, dots),
        flush=True,
    )


if __name__ == "__main__":
    geometry()
    shoulder()
