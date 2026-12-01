"""Certify the one-plane supercritical disk example using system MPFR and rationals."""

import ctypes
import ctypes.util
from fractions import Fraction as F
from math import factorial


class MpfrNumber(ctypes.Structure):
    _fields_ = [
        ("precision", ctypes.c_long),
        ("sign", ctypes.c_int),
        ("exponent", ctypes.c_long),
        ("limbs", ctypes.c_void_p),
    ]


mpfr = ctypes.CDLL(ctypes.util.find_library("mpfr") or "libmpfr.so.6")
mp = ctypes.POINTER(MpfrNumber)
mpfr.mpfr_init2.argtypes = [mp, ctypes.c_long]
mpfr.mpfr_clear.argtypes = [mp]
mpfr.mpfr_set_d.argtypes = [mp, ctypes.c_double, ctypes.c_int]
mpfr.mpfr_get_d_2exp.argtypes = [ctypes.POINTER(ctypes.c_long), mp, ctypes.c_int]
mpfr.mpfr_get_d_2exp.restype = ctypes.c_double
for function in (mpfr.mpfr_jn, mpfr.mpfr_yn):
    function.argtypes = [mp, ctypes.c_long, mp, ctypes.c_int]


def bessel(function, order, argument):
    """Exact rational endpoints bracketing the Bessel value at a dyadic argument."""
    assert F(float(argument)) == argument
    x, value = MpfrNumber(), MpfrNumber()
    mpfr.mpfr_init2(ctypes.byref(x), 112)
    mpfr.mpfr_init2(ctypes.byref(value), 112)
    try:
        mpfr.mpfr_set_d(ctypes.byref(x), float(argument), 0)
        bounds = []
        for mode in (3, 2):  # MPFR_RNDD, MPFR_RNDU
            function(ctypes.byref(value), order, ctypes.byref(x), mode)
            exponent = ctypes.c_long()
            fraction = mpfr.mpfr_get_d_2exp(
                ctypes.byref(exponent), ctypes.byref(value), mode
            )
            bounds.append(F(fraction) * F(2) ** exponent.value)
        return tuple(bounds)
    finally:
        mpfr.mpfr_clear(ctypes.byref(x))
        mpfr.mpfr_clear(ctypes.byref(value))


def abs_upper(interval):
    return max(map(abs, interval))


def abs_lower(interval):
    lo, hi = interval
    return max(lo, -hi, 0)


def ceil_dyadic(x):
    """Round a nonnegative rational up to a power of two for short exact sums."""
    if not x:
        return F(0)
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    guess = F(2) ** exponent
    return guess if guess >= x else 2 * guess


def main():
    native, support, guard_inner = 32, F(5, 2), F(13, 4)
    first_omitted = 420
    orders = range(first_omitted + 1)
    j = [bessel(mpfr.mpfr_jn, m, native) for m in orders]
    y = [bessel(mpfr.mpfr_yn, m, native) for m in orders]
    h_inner = [
        abs_upper(bessel(mpfr.mpfr_jn, m, guard_inner))
        + abs_upper(bessel(mpfr.mpfr_yn, m, guard_inner))
        for m in orders
    ]

    # At the even order the dominant coefficient is real, at the odd one imaginary.
    for m in (204, 205):
        ratio_lo = abs_lower(j[m]) / abs_upper(y[m])
        ratio_hi = abs_upper(j[m]) / abs_lower(y[m])
        scale = 4 * factorial(m) / (support / 2) ** m
        dominant_lo = scale * ratio_lo / (1 + ratio_hi**2)
        cross_hi = scale * ratio_hi**2
        assert dominant_lo > 5 * 10**89
        assert cross_hi < F(1, 10**180)
        print(f"order {m}: dominant >5e89, cross <1e-180")

    # Nicholson monotonicity bounds all H_m on the transition by their inner values.
    field, derivative = F(1), F(1)  # incident plane and its radial derivative
    for m in range(first_omitted):
        ratio = abs_upper(j[m]) / max(abs_lower(j[m]), abs_lower(y[m]))
        weight = 1 if m == 0 else 2
        field += ceil_dyadic(weight * ratio * h_inner[m])
        derivative += ceil_dyadic(
            weight * ratio * (h_inner[abs(m - 1)] + h_inner[m + 1]) / 2
        )

    # S_m=(b/2)^m |H_m(r0)|/(m! |Y_m(b)|) majorizes a scattered summand.
    n = first_omitted
    assert y[n][1] < y[n - 1][0] and y[n - 1][1] < 0
    first = (F(native, 2) ** n / factorial(n)) * h_inner[n] / abs_lower(y[n])
    ratio = (
        F(native, 2 * (n + 1))
        * (2 / guard_inner + F(1, n))
        / (F(2, native) - F(1, n))
    )
    assert ratio < F(1, 2)
    field += 2 * first / (1 - ratio)
    derivative += 2 * first * (
        (1 + n / guard_inner) / (1 - ratio)
        + ratio / (guard_inner * (1 - ratio) ** 2)
    )
    assert field < 10**68 and derivative < 10**70
    print("transition bounds: |U| <1e68 and |d_r U| <1e70")

    # All remaining constants are bounded using sqrt(pi)*3.6<7.
    force = 7 * (170 * field + 14 * derivative)
    psi_cost = 250
    delta = F(1, 20)
    assert force < 2 * 10**72
    assert psi_cost * force / delta < 10**76
    print("uniform spectral-test upper cost <1e76; uniform source lower cost >2e89")
    assert bessel(mpfr.mpfr_jn, 0, support)[1] < 0
    assert bessel(mpfr.mpfr_jn, 1, F(15, 4))[0] > 0
    assert F(15, 4) ** 2 > F(21, 20) * F(18, 5) ** 2
    print("J_0(2.5)<0, J_1(3.75)>0, (3.75/3.6)^2>1.05")


if __name__ == "__main__":
    main()
