"""Count Dirichlet disk eigenvalues below one for a disk of radius 32."""

from fractions import Fraction
from math import factorial


def bessel_sign_at_32(order):
    """The signed partial sum and the next one enclose J_order(32)."""
    term = Fraction(16**order, factorial(order))
    partial = term
    for index in range(1, 100):
        term *= Fraction(-256, index * (index + order))
        partial += term
    # All subsequent absolute term ratios are below 256 / 100**2.
    adjacent = partial - term * Fraction(256, 100 * (100 + order))
    assert partial * adjacent > 0
    return 1 if partial > 0 else -1


def disk_count():
    # For orders n >= 32 the angular energy alone gives quotient >= 1.
    # Interlacing of positive consecutive-order Bessel zeros gives
    # count(n) - count(n+1) in {0,1}. The endpoint sign fixes its parity.
    radial_count = 0
    total = 0
    for order in range(31, -1, -1):
        sign = bessel_sign_at_32(order)
        if (-1) ** radial_count != sign:
            radial_count += 1
        total += radial_count * (1 if order == 0 else 2)
    return total


if __name__ == "__main__":
    count = disk_count()
    assert count == 240
    print(f"{count} disk modes through one; tree depth at most {count // 3}.")
