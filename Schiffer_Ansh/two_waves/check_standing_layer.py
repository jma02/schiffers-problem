"""Algebra checks for opposite-incidences-at-all-layer-radii.md.
Python 3. Uses integer angular data and exact rational scale ratios.
"""
from fractions import Fraction as Q


def positive_mode(a, b):
    return (a-1j*b)/2


def check_basis(rows):
    (a, b), (c, d) = rows
    det = a*d-b*c
    assert det != 0
    u, v = positive_mode(a, b), positive_mode(c, d)
    assert (d*u-b*v)/det == positive_mode(1, 0)
    assert (-c*u+a*v)/det == positive_mode(0, 1)
    for i in range(-3, 4):
        for j in range(-3, 4):
            assert (u*j-v*i == 0) == (i == 0 and j == 0)


def check_scales(M, H):
    # The inner source is divided by M, the outer source by 1.
    a, b = 1/M, H
    A, B = a/(a+b), b/(a+b)
    assert A+B == 1 and B/A == M*H


def parity():
    for p in (1, -1, 1j, -1j):
        for q in (3, -2j):
            c, s = (p+q)/2, (p-q)/(2j)
            assert p == c+1j*s and q == c-1j*s
    for l in range(8):
        # Plane wave coefficients after dropping the common i^l phase.
        assert (1+(-1)**l)/2 == (1 if l % 2 == 0 else 0)
        assert (1-(-1)**l)/(2j) == (-1j if l % 2 == 1 else 0)


if __name__ == "__main__":
    parity()
    for matrix in [((1, 0), (0, 1)), ((0, -2), (3, 2)), ((1, 2), (2, 3))]:
        check_basis(matrix)
    for i in (1, 5, 30):
        for j in (1, 10, 30):
            check_scales(Q(10)**i, Q(10)**(-j))
    print("Standing-wave changes, parity, independence and scale ratio passed.")
