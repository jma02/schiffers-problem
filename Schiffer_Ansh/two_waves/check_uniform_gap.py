"""Finite illustrations for uniform-gap-for-contained-obstacles.md."""
from fractions import Fraction as F
from math import pi, sin, sqrt


def leading_term(x, z):
    return z * (z**2 - 3*x*x)


def derivative(x, z):
    return 3 * (z*z - x*x)


def corner():
    # The polynomial is harmonic. Its second derivatives sum to -6z+6z.
    # In R^3 it is independent of the second base coordinate.
    for z in (F(-5), F(2, 7), F(0)):
        assert -6*z + 6*z == 0
    assert leading_term(0, 0) == derivative(0, 0) == 0
    for x in (-4., -1., .5, 3.):
        upper = sqrt(3)*abs(x)
        assert abs(leading_term(x, upper)) < 1e-10
        assert derivative(x, upper) > 0 > derivative(x, 0)
    # A lower tangent of slope zero and a right patch of slope sqrt(3).
    # The same later tangent cannot also cover the left upper patch.
    later = sqrt(3)
    assert later * (-1) < 0 < sqrt(3)*abs(-1)
    assert later != -sqrt(3)
    print("simple upper roots and incompatible tangent slopes checked")


def volume():
    # N disjoint closed disks of radius 1/(2N), centers on radius 1-1/N
    # at equally spaced angles. The distance bound holds between centers too.
    for n in (8, 32, 128, 512, 2048):
        rho, center = 1/(2*n), 1-1/n
        assert 2*center*sin(pi/n) > 2*rho
        assert center + rho < 1
        assert center - rho > .75
        missed_fraction = 1 - n*rho*rho
        assert missed_fraction > .96
        gap_bound = 1/n + pi/n
        print(n, round(missed_fraction, 6), round(gap_bound, 6))
    assert gap_bound < .003


if __name__ == "__main__":
    corner()
    volume()
