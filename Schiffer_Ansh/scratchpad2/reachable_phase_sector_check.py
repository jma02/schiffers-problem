"""Exact Bessel signs for the two-negative-mode, one-interface sector control."""

from fractions import Fraction as F
from math import factorial


def normalized_bessel_bounds(order, argument, terms=60):
    """Bracket 2^n n! J_n(x)/x^n by alternating-series bounds."""
    x = F(argument)
    term = value = F(1)
    for j in range(1, terms + 1):
        term *= -(x * x) / (4 * j * (order + j))
        value += term
    ratio = x * x / (4 * (terms + 1) * (order + terms + 1))
    assert ratio < 1
    neighbor = value - ratio * term
    return min(value, neighbor), max(value, neighbor)


for order, argument, sign in [(8, "13", -1), (8, "16.4", 1), (12, "16.5", 1)]:
    lower, upper = normalized_bessel_bounds(order, argument)
    assert (lower > 0) if sign == 1 else (upper < 0)
    multiplier = (float(argument) / 2) ** order / factorial(order)
    print(f"J_{order}({argument}) has sign {sign:+d}; value {float(lower) * multiplier:.9g}")

# The first two order-12 radial zeros cannot both occur by 16.5.
# The exact turning point c=sqrt(12^2-1/4) is larger than 11.98.
assert F("11.98") ** 2 < 12**2 - F(1, 4)
assert F("11.98") + F(3, 2) * F("3.1415") > F("16.5")
