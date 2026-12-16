"""Finite checks for a-forced-circle-at-the-crossing.md (standard library).

The crossing itself and the nonvanishing of the exterior radial column
are checked separately in check_center_value.py and check_exterior_radii.py.
These tests check identities and examples, not the limiting argument.
"""
from itertools import product
from math import cosh, sinh, log


def check_histories():
    # Independent trial derivatives in a single row of (10) and (11).
    args = (0, 1, -1j, 2+3j)
    count = 0
    for ao, ai, do, di, dz, dI, dv in product(args, repeat=7):
        beta = -ai*dI - di*dv
        alpha = -ao*dz + ai*dI + (di-do)*dv
        assert alpha + ao*dz + do*dv + beta == 0
        assert ai*dI + di*dv + beta == 0
        for edge in args:
            alpha_one = -ao*dz - (do+edge)*dv
            assert alpha_one + ao*dz + do*dv + edge*dv == 0
        count += 1
    print("History identities checked in", count, "scalar examples")


def check_rank():
    # Positive inner-to-outer ratio for j=1, negative for j=20.
    # Normalize the outer derivative to one for each pair of rows.
    offset = log(26.19758/19.90988)
    count = 0
    for c, d, y in product((.1, 1, 6), (-3, -.7, -.01), (0, 1e-7, .1, 1, 2)):
        x = y + offset
        # Outer position x alone always has real rank two.
        assert cosh(x) > 0 and sinh(x) > 0
        for f in (cosh, sinh):
            det = f(x)*d*f(20*y) - f(20*x)*c*f(y)
            if y == 0 and f == sinh:
                assert det == 0
            else:
                assert det < 0
        # Opposite labels of order one give complex independence
        # even at y = 0. In the real basis compare cosine and -i sine.
        assert abs(cosh(x)*c*sinh(y) - sinh(x)*c*cosh(y)) > .01
        count += 1
    print("Column tests including the loss of real rank at equality:", count)


def check_geometric_average():
    # Maximize over both signs, allowing each component to be discarded.
    for m in (1, 2, 5, 20, 80, 300):
        levels = [2.0**(-j) for j in range(m)]
        for h, factor in product(levels, (0, .5, 1, 3, 9.9999, 10, 10.0001, 21)):
            u = factor*h
            upper = sum(1+u/t for t in levels if u <= 10*t)
            assert upper <= m+20+1e-10
            if u > 10:
                assert upper == 0
    print("Geometric average checked through 300 levels")


if __name__ == "__main__":
    check_histories()
    check_rank()
    check_geometric_average()
