"""Finite algebra and sector checks used in the two-turn argument."""
import cmath
from fractions import Fraction
from math import factorial, pi


def hermite(n):
    p = [0]*(n+1)
    for j in range(n//2+1):
        p[n-2*j] = Fraction((-1)**j * factorial(n),
                            2**j * factorial(j) * factorial(n-2*j))
    return p


for n in range(1, 41):
    p = hermite(n)
    assert [(j+1)*v for j, v in enumerate(p[1:])] == [n*v for v in hermite(n-1)]
    assert (p[0] == 0) == (n % 2 == 1)
    if n >= 2:
        q = [0]+hermite(n-1)
        for j, v in enumerate(hermite(n-2)):
            q[j] -= (n-1)*v
        assert p == q
    M = 8*pi*(n+1)
    assert (n+1)*(1-4*pi/M) > n

for H in [12., 24., 48.]:
    for v in [pi, 4*pi]:
        assert abs(cmath.exp(-(H+1j*v)/2)/cmath.exp(-H/2)
                   - (-1j if v == pi else 1)) < 1e-12
    for y in [0, pi, 10*pi]:
        h = H+1j*y
        M = 12*pi
        assert abs((h+1j*h*h/(2*M)).real-H*(1-y/M)) < 1e-12

# Entire exp(-h^2) is smaller than every fixed power e^(-m H)
# on each fixed strip, yet fails the return identity and (9).
for H in [30, 60, 120]:
    log_ratio = -((H+4j*pi)**2).real+H**2
    assert log_ratio > 150
    assert H**2/cmath.exp(H).real < 1e-8

for v in [1e-5+1j, -20+0.03j, 6j, 1e7+3j]:
    h = 2*cmath.log(100+cmath.sqrt(v))
    assert h.real >= 2*cmath.log(100).real and 0 < h.imag < pi
print("40 exact Hermite identities, both turns, strip bounds and flat-error example passed.")
