"""Prove the displayed planar exterior-area thresholds with rational arithmetic."""

from fractions import Fraction as F
from math import factorial


def bessel_bounds(m, x):
    """Consecutive partial sums after the Taylor terms start decreasing."""
    term = (x / 2) ** m / factorial(m)
    total = term
    for i in range(1, 21):
        term *= -x * x / (4 * i * (m + i))
        total += term
    next_term = -term * x * x / (4 * 21 * (m + 21))
    assert abs(next_term) < abs(term)
    return total + next_term, total


def area_lower(a, pi_lower, zero_lower):
    coefficients = F(0)
    for m in range(1, 4):
        if m < a:
            jm_lower, _ = bessel_bounds(m, a)
            _, next_upper = bessel_bounds(m + 1, a)
            assert jm_lower > 0
            coefficients += max(F(0), next_upper / jm_lower - m / a)
    return 1 / (2 / (pi_lower * zero_lower**2) + coefficients / (2 * pi_lower * a))


if __name__ == "__main__":
    # Machin's formula, with a lower sum at 1/5 and an upper sum at 1/239.
    atan_lower = sum((-1) ** j * F(1, 5) ** (2*j + 1) / (2*j + 1) for j in range(6))
    pi_lower = F("3.14159")
    assert pi_lower < 16 * atan_lower - F(4, 239)
    zero_lower = F("2.4048")
    largest = F("3.83")
    # J_3 is positive through 3.83 by the first two series terms.
    # Monotonicity of x^(-m) J_m and these endpoint tests descend to J_1.
    assert largest**2 < 16
    assert all(bessel_bounds(m, largest)[0] > 0 for m in (2, 1))
    assert bessel_bounds(0, zero_lower)[0] > 0
    for radius in ("2.30", "3.00", "3.50", "3.70", "3.80", "3.83"):
        lower = area_lower(F(radius), pi_lower, zero_lower)
        thousandths = (1000 * lower).__floor__()
        assert F(thousandths, 1000) < lower
        print(f"{radius}  {thousandths // 1000}.{thousandths % 1000:03d}")
