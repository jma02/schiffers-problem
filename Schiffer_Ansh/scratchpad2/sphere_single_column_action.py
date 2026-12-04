"""Rational upper bound for the effective single-plane action on 15 <= kR <= 18.4.

Only the integer factorial and Fraction are needed. The positive Hankel
polynomial Q_l(x) is evaluated by Horner's rule in 1/x^2.
"""

from fractions import Fraction as F
from math import factorial


def hankel_polynomial(degree):
    return [
        F(factorial(2 * m) * factorial(degree + m),
          (4 ** m) * factorial(m) ** 2 * factorial(degree - m))
        for m in range(degree + 1)
    ]


def reciprocal_pressure(coefficients, radius):
    value = F(0)
    for coefficient in reversed(coefficients):
        value = value / radius ** 2 + coefficient
    return 1 / value


def upward(value, scale=10 ** 9):
    return F(-(-value.numerator * scale // value.denominator), scale)


def downward(value, scale=10 ** 9):
    return F(value.numerator * scale // value.denominator, scale)


last = 40
first_tail = last + 1
upper_radius = F(92, 5)
odd_factorial = factorial(2 * first_tail) // (2 ** first_tail * factorial(first_tail))
first_bound = (2 * first_tail + 1) * upper_radius ** (2 * first_tail) / odd_factorial ** 2
ratio = F(2 * first_tail + 3, 2 * first_tail + 1) * (
    upper_radius / (2 * first_tail + 1)
) ** 2
tail = upward(first_bound / (1 - ratio))
polynomials = [hankel_polynomial(degree) for degree in range(last + 1)]
largest = F(0)
previous = None

for step in range(35):
    radius = 15 + F(step, 10)
    current = [reciprocal_pressure(poly, radius) for poly in polynomials]
    if previous is not None:
        # R_l increases with radius and 0<R_l<=1. R_l^2<=R_l bounds the tail.
        numerator = tail + sum(
            (2 * degree + 1) * upward(value ** 2)
            for degree, value in enumerate(current)
        )
        denominator = sum(
            (2 * degree + 1) * downward(value)
            for degree, value in enumerate(previous)
        )
        largest = max(largest, 2 * numerator / denominator)
    previous = current

assert largest < F(8, 5)
assert (upper_radius - 15) * F(8, 5) < 6
assert F(22, 7) ** 2 / (upper_radius - 15) ** 2 + F(30, 15 ** 2) < 1
print("Upper bound for pointwise effective speed:", upward(largest, 10 ** 5))
print("Upper bound for entire signed-radius interval:", (upper_radius - 15) * F(8, 5))
