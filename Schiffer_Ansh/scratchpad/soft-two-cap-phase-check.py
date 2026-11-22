"""Certify two distinct physical conormal phases on a 3D sphere at ka=8."""

from fractions import Fraction
from math import factorial


def add(z, w):
    return z[0] + w[0], z[1] + w[1]


def scale(c, z):
    return c * z[0], c * z[1]


def times(z, w):
    return z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0]


def inverse(z):
    s = z[0] * z[0] + z[1] * z[1]
    return z[0] / s, -z[1] / s


def sums(t, angle_cosine, degree):
    """The omitted common scalar (-i/t)exp(-it) cannot affect independence."""
    prev_h, h = (Fraction(1), Fraction()), (Fraction(), Fraction(-1))
    prev_leg, leg = Fraction(), Fraction(1)
    iphase, value = (Fraction(1), Fraction()), (Fraction(), Fraction())
    for ell in range(degree + 1):
        value = add(value, scale((2 * ell + 1) * leg, times(iphase, inverse(h))))
        # H_l=t exp(-it) h_l, with H_{-1}=1 and H_0=-i.
        prev_h, h = h, add(scale((2 * ell + 1) / t, h), scale(-1, prev_h))
        prev_leg, leg = leg, ((2 * ell + 1) * angle_cosine * leg - ell * prev_leg) / (ell + 1)
        iphase = -iphase[1], iphase[0]
    return value


def tail(t, degree):
    # |P_l|<=1. The highest positive coefficient in t²|h_l(t)|² gives
    # |1/H_l| <= t^l/(2l-1)!!. After this point the majorant ratio decreases.
    ell = degree + 1
    odd_factorial = factorial(2 * ell) // (2**ell * factorial(ell))
    first = (2 * ell + 1) * t**ell / odd_factorial
    ratio = Fraction(2 * ell + 3, (2 * ell + 1) ** 2) * t
    assert ratio < 1
    return first / (1 - ratio)


t, degree = Fraction(8), 36
a = sums(t, Fraction(-1, 2), degree)
b = sums(t, Fraction(0), degree)
det = a[0] * b[1] - a[1] * b[0]
remainder = tail(t, degree)
error = remainder * sum(abs(s) for s in a + b) + remainder**2
assert abs(det) > error
assert Fraction(-617, 1000) < (det - error) / t**2
assert (det + error) / t**2 < Fraction(-616, 1000)
print("Signed reduced determinant %.12g, certified error < %.3g." % (float(det), float(error)))
print("Physical determinant divided by k^2 is strictly between -0.617 and -0.616.")
