"""Deterministic checks of the local Laplace estimate. No numerical PDE input."""
from fractions import Fraction as F
from math import comb, prod, log


def binomial(a, j):
    return prod((a-i) / (i+1) for i in range(j))


def coefficient(m, j):
    # Even part of exp(2 i m arcsin(v/2)) divided by sqrt(1-v^2/4).
    g = sum(comb(2*m, 2*l)*binomial(F(m-l)-F(1, 2), j-l)
            for l in range(min(m, j)+1)) * F(-1, 4)**j
    return g * prod(range(1, 2*j, 2))


for m in range(13):
    a = [coefficient(m, j) for j in range(17)]
    assert a[0] == 1
    for j in range(16):
        assert 2*(j+1)*a[j+1] == ((F(j)+F(1, 2))**2-m*m)*a[j]

for den in [1, 5, 20, 101, 10000]:
    for num in range(den):
        c = F(num, den)
        delta = (1-c)/16
        rho = (1+c)/2
        assert c < rho < 1
        assert rho-1+4*delta == -(1-c)/4
        L = 4/(1-c)
        assert rho-c/L > c  # log(2) < 1
        assert (1+c)/2 < 1
        if c:
            assert 1-c < 1
        H = 1000.0 / float(1-c)
        weight = log(4)/(log(4*float(L))+2*float(delta)*H)
        assert 0 < weight < 1
        assert float(rho)*H + log(weight*H) - (float(c)*H/float(L)+1)*log(2) > float(c)*H

print("208 exact mode recurrences and all scale and disk-chain tests passed.")
