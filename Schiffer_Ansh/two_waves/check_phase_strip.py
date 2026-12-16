"""Algebra of the angular correction and the simultaneous phase selection."""
from fractions import Fraction as F
from math import exp


def strip():
    count = 0
    for j in range(101):
        v = F(j, 100)  # exp(-s)
        chi, cp, cpp = (1-v)**2, 2*v*(1-v), 4*v*v-2*v
        assert cp**2 <= 4*chi and cpp >= -chi
        for r in range(-8, 9):
            th = F(r, 64)
            q = th**2*cpp-chi*v/8
            assert q >= -9*chi/64
            # Quadratic form Delta F + 2|grad B|^2, with
            # grad h=(x,0), grad theta=(0,x), grad B=(y,z).
            a, b = 2*chi+q, q+2
            assert b > 0 and a*b >= q*q+4*th*th*cp*cp
            count += 1
    # Phi'=(1-exp(-s))^3/24 and the limiting linear offset is -11/144.
    for s in (0, 0.1, 1, 2, 5, 30, 100):
        v = exp(-s)
        phi = (s-3*(1-v)+1.5*(1-v*v)-(1-v**3)/3)/24
        assert -1e-14 <= s/24-phi <= 11/144+1e-14
    return count


def phases():
    for j in range(-999, 1000):
        c = F(j, 1000)
        k = (1-abs(c))/4
        for factor in (1-c, 1+c):
            assert factor-k >= 3*k
            assert 2*factor+k <= 4
            assert factor >= 4*k
    return 1999


if __name__ == "__main__":
    print(strip(), "strip inequalities and", phases(), "density margins passed")
