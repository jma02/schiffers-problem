"""Certify the forward-moment test for the sound-soft unit disk at k=1."""

from fractions import Fraction
from math import factorial
from pathlib import Path
import runpy

mpfr_helpers = runpy.run_path(str(Path(__file__).with_name("29-guard-check.py")))
bessel = mpfr_helpers["bessel"]
mpfr = mpfr_helpers["mpfr"]


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def multiply(x, y):
    products = [a * b for a in x for b in y]
    return min(products), max(products)


def square(x):
    hi = max(abs(x[0]), abs(x[1])) ** 2
    lo = max(x[0], -x[1], 0) ** 2
    return lo, hi


def divide_positive(x, y):
    assert y[0] > 0
    return multiply(x, (1 / y[1], 1 / y[0]))


def negate(x):
    return -x[1], -x[0]


def main():
    # S = F(0) and T = -F''(0), omitting their common complex factor.
    sr = si = tr = ti = (Fraction(0), Fraction(0))
    omitted = 16
    for m in range(omitted):
        j = bessel(mpfr.mpfr_jn, m, 1)
        y = bessel(mpfr.mpfr_yn, m, 1)
        denominator = add(square(j), square(y))
        re = divide_positive(square(j), denominator)
        im = divide_positive(negate(multiply(j, y)), denominator)
        weight = 1 if m == 0 else 2
        sr = add(sr, multiply(re, (weight, weight)))
        si = add(si, multiply(im, (weight, weight)))
        moment_weight = weight * m * m
        tr = add(tr, multiply(re, (moment_weight, moment_weight)))
        ti = add(ti, multiply(im, (moment_weight, moment_weight)))

    # |J_m(1)/H_m(1)| <= 2 / (2^m m!). Successive m²-weighted
    # upper bounds have ratio (m+1)/(2m²) < 1/2 for m >= 16.
    tail = Fraction(8 * omitted**2, 2**omitted * factorial(omitted))
    sr, si, tr, ti = [add(x, (-tail, tail)) for x in (sr, si, tr, ti)]
    scale = add(square(sr), square(si))
    re = divide_positive(add(multiply(tr, sr), multiply(ti, si)), scale)
    im = divide_positive(add(multiply(tr, si), negate(multiply(ti, sr))), scale)
    # For F''/F the two expectations are -Re(F''/F) and Im(F''/F).
    required = add(re, square(im))
    for name, interval in [("transverse second moment", re), ("axial mean", im),
                           ("required squared radius", required)]:
        print(f"{name}: {float(interval[0]):.12f} to {float(interval[1]):.12f}")
    assert re[0] > Fraction(698, 1000)
    assert im[1] < -Fraction(577, 1000)
    assert required[0] > Fraction(1031, 1000)


if __name__ == "__main__":
    main()
