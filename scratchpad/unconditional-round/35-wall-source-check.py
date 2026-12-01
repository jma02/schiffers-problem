"""Bounds for the two-mode rectangular guard, using the MPFR routines from check 29."""

from fractions import Fraction as F
from math import factorial
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace


guard = SimpleNamespace(**run_path(str(Path(__file__).with_name("29-guard-check.py"))))


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def negate(a):
    return -a[1], -a[0]


def mul(a, b):
    products = [x * y for x in a for y in b]
    return min(products), max(products)


def integer_enclosure(a):
    return a[0].numerator // a[0].denominator, -((-a[1]).numerator // a[1].denominator)


def bessel_table(radius, size):
    return [(guard.bessel(guard.mpfr.mpfr_jn, m, radius),
             guard.bessel(guard.mpfr.mpfr_yn, m, radius)) for m in range(size)]


def bound_series(radius, outer, interior):
    """Bounds on the field, both spatial derivatives, and omitted field at this radius."""
    n = len(outer) - 1
    magnitude = [guard.abs_upper(j) + guard.abs_upper(y) for j, y in interior]
    field, radial, tangential = F(1), F(1), F(1)
    for m, (j, y) in enumerate(outer[:-1]):
        weight = (1 if m == 0 else 2) * guard.abs_upper(j) / max(
            guard.abs_lower(j), guard.abs_lower(y))
        field += guard.ceil_dyadic(weight * magnitude[m])
        radial += guard.ceil_dyadic(
            weight * (magnitude[abs(m - 1)] + magnitude[m + 1]) / 2)
        tangential += guard.ceil_dyadic(weight * m * magnitude[m] / radius)

    assert outer[n][1][1] < outer[n - 1][1][0] and outer[n - 1][1][1] < 0
    first = F(16) ** n / factorial(n) * magnitude[n] / guard.abs_lower(outer[n][1])
    ratio = F(16, n + 1) * (2 / radius + F(1, n)) / (F(1, 16) - F(1, n))
    assert ratio < 1
    tail = 2 * first / (1 - ratio)
    weighted_tail = 2 * first * (n / (1 - ratio) + ratio / (1 - ratio) ** 2) / radius
    return field + tail, radial + weighted_tail + tail, tangential + weighted_tail, tail


def main():
    n = 420
    outer = bessel_table(32, n + 1)
    transition = F(51, 16)
    field, radial, _, _ = bound_series(transition, outer, bessel_table(transition, n + 1))
    assert field < 10**71 and radial < 10**73
    lower = F(5, 2)
    _, radial, tangential, _ = bound_series(lower, outer, bessel_table(lower, n + 1))
    assert radial + tangential < 10**92

    radius = F(161, 64)
    sample = bessel_table(radius, n + 1)
    _, _, _, tail = bound_series(radius, outer, sample)
    assert tail < 10**60
    zscale = 2 * 10**87
    for sign in (-1, 0, 1):
        s = F(sign, 192)
        cosine, sine = -2 * s / (1 + s * s), (1 - s * s) / (1 + s * s)
        cm, sm = F(1), F(0)
        # Include the incident plane, whose components each have magnitude <=1.
        real, imag = (-1, 1), (-1, 1)
        for m in range(n):
            j, y = outer[m]
            denom_lo = guard.abs_lower(j) ** 2 + guard.abs_lower(y) ** 2
            denom_hi = guard.abs_upper(j) ** 2 + guard.abs_upper(y) ** 2
            inverse = (1 / denom_hi, 1 / denom_lo)
            ratio_r = mul(mul(j, j), inverse)
            ratio_i = negate(mul(mul(j, y), inverse))
            jr, yr = sample[m]
            term_r = add(mul(ratio_r, jr), negate(mul(ratio_i, yr)))
            term_i = add(mul(ratio_r, yr), mul(ratio_i, jr))
            for _ in range(m % 4):
                term_r, term_i = negate(term_i), term_r
            scalar = -cm * (1 if m == 0 else 2)
            real = add(real, integer_enclosure(mul(term_r, (scalar, scalar))))
            imag = add(imag, integer_enclosure(mul(term_i, (scalar, scalar))))
            cm, sm = cosine * cm - sine * sm, sine * cm + cosine * sm
        real = add(real, (-tail, tail))
        imag = add(imag, (-tail, tail))
        # Fixed absolute boxes including movement anywhere in the sample ball.
        loss = F(10**92, 10**7)
        real = ((real[0] - loss) / zscale, (real[1] + loss) / zscale)
        imag = ((imag[0] - loss) / zscale, (imag[1] + loss) / zscale)
        if sign:
            assert real[0] > F(51, 100) and real[1] < F(56, 100)
            oriented = imag if sign == 1 else negate(imag)
            assert oriented[0] > F(80, 100) and oriented[1] < F(85, 100)
        else:
            assert real[0] > F(-102, 100) and real[1] < F(-98, 100)
            assert imag[0] > F(-1, 100) and imag[1] < F(1, 100)
    print("All three complex-field boxes certified on balls of radius 1e-7.")
    print("Transition: |U|<1e71 and |d_r U|<1e73; near the three balls: |grad U|<1e92.")


if __name__ == "__main__":
    main()
