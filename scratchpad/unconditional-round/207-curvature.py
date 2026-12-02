"""Test positive-curvature contacts near three unresolved sites at native kR=2.19."""

from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
polygon = import_module("204-face-cones")
walls = polygon.walls
RADIUS = F(219, 100)
TESTS = [
    (1, F(27, 8), F(1, 8), [(5.375, 0.1875, 7.4375), (5.375, 0.1875, 8.0)]),
    (5, F(-7, 16), F(1, 4), [(5.0625, 0.125, 7.4375), (5.1875, 0.15625, 7.4375)]),
    (
        14,
        F(351, 64),
        F(1, 8),
        [
            (l, e, s)
            for l in (6.90625, 6.921875, 6.9375, 7)
            for e in (0.515625, 0.51953125, 0.5234375, 0.525390625)
            for s in (7.25, 7.375, 7.4375)
        ],
    ),
]


def certify(face, x, rho, weights):
    a, b, c = polygon.FACETS[face]
    y = (c - a * x) / b if b else F(0)
    facet = tuple(map(float, (a, b, c)))
    # Floating arithmetic only selects this initial closed polar rectangle.
    nr, nt = 1 << 13, 1 << 14
    r = np.hypot(float(x), float(y))
    angle = np.arctan2(float(y), float(x))
    ri = int((r - 2.5) / 29.5 * nr)
    ti = int((angle / np.pi + 1) * nt / 2)
    rlo = F(5, 2) + F(59, 2) * F(ri - 1, nr)
    rhi = F(5, 2) + F(59, 2) * F(ri + 2, nr)
    assert rlo**2 < x * x + y * y < rhi**2

    # Each boundary ray has angle within pi/2 of the test point. Its signed
    # determinant with (x,y) proves exact containment between the two rays.
    for index, left in ((ti - 1, True), (ti + 2, False)):
        theta = walls.wall.PI * walls.const(F(2 * index, nt) - 1)
        sn, cs = walls.wall.trig(theta)
        dot = cs * walls.const(x) + sn * walls.const(y)
        cross = cs * walls.const(y) - sn * walls.const(x)
        assert dot.lo > 0 and (cross.lo > 0 if left else cross.hi < 0)

    ii, jj = np.meshgrid(range(ri - 1, ri + 2), range(ti - 1, ti + 2), indexing="ij")
    rr, tt = ii.ravel(), jj.ravel()
    for depth in range(9):
        passed = walls.test(
            RADIUS, facet, rr, tt, nr, nt, "square", extra=tuple(weights), rho_min=rho
        )
        rr, tt = rr[~passed], tt[~passed]
        if not len(rr):
            print(
                f"Face {face}, x={x}, y={y}, rho >= {rho}: all nine initial "
                f"polar cells closed by depth {depth}.",
                flush=True,
            )
            return
        if len(rr) > 7000:
            raise ValueError("unresolved positive-curvature contacts")
        rr = 2 * np.repeat(rr, 4) + np.tile([0, 0, 1, 1], len(rr))
        tt = 2 * np.repeat(tt, 4) + np.tile([0, 1, 0, 1], len(tt))
        nr *= 2
        nt *= 2
    raise ValueError("unresolved positive-curvature contacts")


if __name__ == "__main__":
    walls.wall.verify_constants()
    for case in TESTS:
        certify(*case)
