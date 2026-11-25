"""Exact 3D partial-wave check and numerical 2D quadrature for the source enclosure."""

from fractions import Fraction
from math import hypot, log, pi, sqrt


def hankel_modulus_square_factor(order, argument):
    """Return x^2 |h_l(x)|^2 using its finite positive polynomial."""
    term = Fraction(1)
    total = term
    for index in range(order):
        term *= Fraction(
            (order + index + 1) * (order - index) * (2 * index + 1),
            2 * (index + 1),
        ) / argument**2
        total += term
    return total


def sphere_check():
    x = Fraction(17, 10)
    cutoff = 10
    partial = sum(
        Fraction(2 * order + 1) / hankel_modulus_square_factor(order, x)
        for order in range(cutoff)
    )
    leading = 1
    for odd in range(1, 2 * cutoff, 2):
        leading *= odd
    first_tail_bound = (2 * cutoff + 1) * x ** (2 * cutoff) / leading**2
    ratio = Fraction(2 * cutoff + 3, (2 * cutoff + 1) ** 3) * x**2
    upper = partial + first_tail_bound / (1 - ratio)
    assert 4 < partial < upper < Fraction(526592, 100000)
    assert x**2 * upper < Fraction(391, 100) ** 2
    assert Fraction(1259, 1000) ** 3 < 2
    assert Fraction(391, 100) < Fraction(1259, 1000) * Fraction(314, 100)
    return float(partial), float(x * sqrt(upper))


def planar_green_modulus(z):
    """Only positive z <= 3.41 occur in this illustrative quadrature."""
    j0 = 1.0
    term = 1.0
    harmonic = 0.0
    regular_y = 0.0
    for index in range(1, 35):
        term *= -(z * z) / (4 * index * index)
        j0 += term
        harmonic += 1 / index
        regular_y -= harmonic * term
    euler_gamma = 0.5772156649015329
    y0 = (2 / pi) * ((log(z / 2) + euler_gamma) * j0 + regular_y)
    return hypot(j0, y0) / 4


def planar_threshold(intervals):
    length = 2 * sqrt(2) * 2.4048255576957728
    integral = 0.0
    for index in range(1, intervals + 1):
        t = index / intervals
        value = length * t * planar_green_modulus(length * t * t / 2)
        weight = 1 if index == intervals else (4 if index % 2 else 2)
        integral += weight * value
    integral /= 3 * intervals
    return length / (2 * integral)


if __name__ == "__main__":
    print("3D normalized squared norm and mass-radius bound", sphere_check())
    for intervals in (4096, 16384, 65536):
        print("2D quadrature", intervals, planar_threshold(intervals))
