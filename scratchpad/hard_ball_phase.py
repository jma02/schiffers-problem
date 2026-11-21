"""Rational interval certificate for one hard sphere's phase outside a core."""

from fractions import Fraction as F
from math import factorial, isqrt


def scale(q, v):
    a, b = q*v[0], q*v[1]
    return min(a, b), max(a, b)


def subtract(u, v):
    return u[0]-v[1], u[1]-v[0]


def square(v):
    lo = 0 if v[0] <= 0 <= v[1] else min(abs(v[0]), abs(v[1]))
    return lo**2, max(v[0]**2, v[1]**2)


def trig(x, odd):
    assert 0 < x <= 1
    terms = [(-1)**i * x**(2*i + odd) / factorial(2*i + odd) for i in range(24)]
    ends = sum(terms[:-1]), sum(terms)
    return min(ends), max(ends)


def bessel(x, n):
    s, c = trig(x, 1), trig(x, 0)
    regular = [scale(1/x, s), subtract(scale(1/x**2, s), scale(1/x, c))]
    irregular = [scale(-1/x, c), subtract(scale(-1/x**2, c), scale(1/x, s))]
    for ell in range(1, n):
        for vals in (regular, irregular):
            vals.append(subtract(scale((2*ell+1)/x, vals[-1]), vals[-2]))
    return regular, irregular


def certificate(eta, cutoff=12):
    ja, ya = bessel(F(1), cutoff + 1)
    jr, yr = bessel(eta, cutoff)
    low, digits = F(0), 10**12
    for ell in range(cutoff + 1):
        dj = square(subtract(scale(ell, ja[ell]), ja[ell+1]))
        dy = square(subtract(scale(ell, ya[ell]), ya[ell+1]))
        high_h = square(jr[ell])[1] + square(yr[ell])[1]
        upper_sq = (2*ell+1)**2 * dj[1] * high_h / (dj[0] + dy[0])
        low += F(isqrt(int(upper_sq * digits**2)) + 1, digits)
    n = cutoff + 1
    first = F(n+1, factorial(n)) / eta**(n+1)
    ratio = F(n+2, (n+1)**2) / eta
    assert ratio < 1
    return low, first / (1-ratio)


if __name__ == "__main__":
    for eta in (F(96, 100), F(97, 100), F(1)):
        low, tail = certificate(eta)
        print(f"ka=1, r/a >= {float(eta):.2f}: low-degree upper {float(low):.9f}, "
              f"tail upper {float(tail):.2e}, certifies |s|<1: {low+tail < 1}")
        assert (low + tail < 1) == (eta >= F(97, 100))
        if eta == F(97, 100):
            assert low < F(996420318, 10**9) and tail < F(374, 10**11)
