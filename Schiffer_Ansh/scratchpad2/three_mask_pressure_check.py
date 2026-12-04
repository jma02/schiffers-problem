"""Exact rational checks for the three unchanged receiver masks. Python 3."""

from fractions import Fraction as F
from math import isqrt


def sqrt_upper(x):
    scale = 10**12
    return F(isqrt((x.numerator * scale**2) // x.denominator) + 1, scale)


def constants(x):
    m2 = (1 + 20 * x**2)**2 + (F(184, 25) * x)**2
    floor = (1 - 20 * x**2)**2 - (F(184, 25) * x)**2
    load = F(3, 2) * (3 + (F(1, 3) + x) / (1 - 3 * x)) * x
    b = sqrt_upper(m2) * load
    phase_turn = (2 + F(22, 7) + sqrt_upper(F(2))) / 3
    return ((F(19, 100) * floor - phase_turn * b) / m2,
            (F(5, 9) * floor - sqrt_upper(F(2)) * b) / m2)


def main():
    # Positivity of 4 sin²r+(cos r−sin r/r)²/3−(.57)² when r≥2.
    h = F(57, 100)**2
    assert (4 - h) * (F(1, 3) - h) - h / 12 > 0
    for allowed, divisor in ((100, 13), (90, 16), (64, 100)):
        high, low = constants(F(1, allowed))
        assert min(high, low) > F(1, divisor)
        print(f"kR <= 1/{allowed}: high {float(high):.8f}, low {float(low):.8f} > 1/{divisor}")
    # Two-sided real error on the common reporting sphere from the screened lift.
    x = F(1, 20)
    correction = (F(1, 3) + x) / (1 - 3*x) * (4 + 4/(1 - 3*x)) + 4/(1 - 3*x)
    assert F(3, 2) * (F(9, 2) + correction) < 20


if __name__ == "__main__":
    main()
