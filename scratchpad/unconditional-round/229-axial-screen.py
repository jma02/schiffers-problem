"""Rational bound for one grazing-wave channel of the sound-soft segment."""

from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial

A = F(9, 10)
V = A*A/2
ALPHA = V/4
G2 = 1 + ALPHA**2/2


def log_bounds(x):
    z = (x-1)/(x+1)
    partial = 2*sum(z**(2*i+1)/(2*i+1) for i in range(24))
    tail = 2*abs(z)**49/(49*(1-z*z))
    return partial-tail, partial+tail


def moment(power, n):
    n = abs(n)
    if n > power or (power-n) % 2:
        return F(0)
    return F(comb(power, (power-n)//2), 2**power)


@lru_cache(None)
def gm(power, n):
    return moment(power, n) - ALPHA*(moment(power, n+2) + moment(power, n-2))/2


def verify():
    h256 = sum(F(1, i) for i in range(1, 257))
    log2 = log_bounds(F(2))
    loga = log_bounds(A)
    gamma_lo = h256 - 10*log2[1] + loga[0] - log_bounds(F(257, 256))[1]
    gamma_hi = h256 - 10*log2[0] + loga[1]
    assert F(-92, 100) < gamma_lo < gamma_hi < F(-91, 100)

    # The residual of g=1-alpha*cos(2t) at mu=-alpha*V/2 contains
    # only cos(2t) and cos(4t). The first excited symmetric level is >=4-V.
    mu = -ALPHA*V/2
    residual_sq = (mu**2*ALPHA**2 + (V*ALPHA/2)**2)/(2*G2)
    leak_sq = residual_sq/(4-V-mu)**2
    assert leak_sq < F(1, 175**2)
    assert 2*leak_sq < F(1, 100**2)

    trunc = 7
    real = F(0)
    correction = F(0)
    harmonic = F(0)
    plane = F(0)
    for l in range(trunc+1):
        if l:
            harmonic += F(1, l)
        degree = 2*l
        column = []
        for n in range(degree+3):
            val = sum((-1)**j*comb(degree, j)*gm(j, n)*gm(degree-j, n)
                      for j in range(degree+1))
            column.append(val/G2)
        c = (-A*A/4)**l/factorial(l)**2
        real += c*column[0]
        correction += c*(-harmonic*column[0]
                         - 2*sum(column[n]/n for n in range(1, len(column))))
        plane += (-A*A)**l*gm(degree, 0)/factorial(degree)

    # For z<=2a and l>=8 the uniform J0 tail is below 1e-8.
    # The log(a|x-y|/2) absolute row integral is log(4/a)<2;
    # H_l<=l and the separate harmonic tail have been included below.
    first = A**(2*(trunc+1))/factorial(trunc+1)**2
    assert 2*first < F(1, 10**8)
    assert 2*(trunc+1)*first < F(1, 10**8)
    tail = F(1, 10**6)
    # Imaginary-part Schur norm <4. Ground/approximate Rayleigh values
    # of each commuting kernel differ by <= 2 ||kernel|| leak_sq.
    rlo, rhi = real - tail - 2*leak_sq, real + tail + 2*leak_sq
    ilo = F(200, 314)*(gamma_lo*real + correction) - tail - 8*leak_sq
    ihi = F(7, 11)*(gamma_hi*real + correction) + tail + 8*leak_sq
    assert F(82, 100) < rlo < rhi < F(83, 100)
    assert F(-49, 100) < ilo < ihi < F(-47, 100)

    # The degree-14 Taylor remainder is at most a^16/16!.
    pnum = plane - (1+ALPHA)*A**16/factorial(16)
    assert pnum > 0 and pnum**2/G2 > F(81, 100)**2
    plo = F(81, 100)-F(1, 100)
    lower_s2 = plo**2*F(82, 100)/(F(83, 100)**2 + F(49, 100)**2)
    assert lower_s2 > F(3, 4)**2
    print("0.82 < Re h < 0.83; -0.49 < Im h < -0.47; |p| > 0.80.")
    print("The grazing one-wave scattering norm of the length-1.8 segment exceeds 0.75.")


if __name__ == "__main__":
    verify()
