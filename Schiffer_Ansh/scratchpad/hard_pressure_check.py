"""Enclose the one-plane-wave radial Neumann pressure using exact arithmetic."""

from fractions import Fraction
from math import prod

from forward_sign_check import hankel_polynomial


def pressure(x, cutoff):
    x = Fraction(x)
    scale = 10**12
    total = 0
    for ell in range(cutoff + 1):
        ar, ai = hankel_polynomial(ell, x)
        br, bi = hankel_polynomial(ell + 1, x)
        real, imag = ell * ar / x - bi, ell * ai / x + br
        term = (2 * ell + 1) * (1 - ell * (ell + 1) / x**2) / (real**2 + imag**2)
        total += term * scale // 1

    ell = cutoff + 1
    first = ((2 * ell + 1) * (1 + ell * (ell + 1) / x**2)
             * x ** (2 * ell + 2) / prod(range(1, 2 * ell, 2))**2)
    # For subsequent indices the first two positive-factor ratios decrease.
    ratio = (Fraction(2 * ell + 3, 2 * ell + 1) * Fraction(ell + 2, ell)
             * x**2 / (2 * ell + 1)**2)
    assert ratio < 1
    error = first / (1 - ratio)
    return Fraction(total, scale) - error, Fraction(total + cutoff + 1, scale) + error


if __name__ == '__main__':
    one_lo, one_hi = pressure(1, 42)
    two_lo, two_hi = pressure(2, 42)
    assert Fraction(-401, 1000) < one_lo < one_hi < Fraction(-400, 1000)
    assert Fraction(122, 1000) < two_lo < two_hi < Fraction(123, 1000)
    for argument in [Fraction(1, 2), 1, 2, 3, 4, 5, 8, 10]:
        lo, hi = pressure(argument, 42)
        print(f'ka={str(argument):>3}  [{float(lo):.10f}, {float(hi):.10f}]')
