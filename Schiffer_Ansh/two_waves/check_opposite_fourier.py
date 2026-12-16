"""Checks for opposite-wave-fourier-obstruction.md. Requires mpmath."""
from math import comb
from fractions import Fraction
import mpmath as mp


def coefficients(a, N=32):
    # B = (a x)/(1-x-a x B(n-1)) with x=1/n.
    # Coefficient k of B(n-1) is sum_{i=1}^k binom(k-1,i-1) B_i.
    b = [0, a]
    shifted = [0, a]
    for k in range(2, N+1):
        b.append(b[-1]+a*sum(shifted[i]*b[k-1-i] for i in range(1, k-1)))
        shifted.append(sum(comb(k-1, i-1)*b[i] for i in range(1, k+1)))
    for j in range(1, N//2+1):
        for k in range(2*j-1, N+1):
            assert b[k] >= a**(2*j-1)*j**(k-2*j+1)
    return b


def tails(c, m, n):
    a = c/2
    rho = abs(mp.hankel1(n, c)/mp.hankel1(n+2*m, c))**2
    r = rho**(1/(4*mp.mpf(m)))*n/a
    ratio = rho*abs(mp.besselj(n+2*m, c)/mp.besselj(n, c))
    s = ratio**(1/(6*mp.mpf(m)))*n/a
    assert abs(r-1) < mp.mpf("0.06")
    assert abs(s-1) < mp.mpf("0.06")
    print("order", m, "scaled roots", mp.nstr(r, 7), mp.nstr(s, 7))


if __name__ == "__main__":
    mp.mp.dps = 50
    for a in (Fraction(1, 4), Fraction(1), Fraction(53, 4)):
        b = coefficients(a)
        assert b[1:5] == [a, a, a+a**3, a+4*a**3]
    for order in (1, 20):
        tails(mp.mpf(34), order, 560)
