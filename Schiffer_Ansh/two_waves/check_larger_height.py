"""Algebra in the one-wave short-analytic-boundary argument."""
from math import sqrt, exp
from cmath import exp as cexp, sqrt as csqrt
from fractions import Fraction as F


def matching():
    for j in range(1, 100):
        p = 1+F(j, 100)
        b = p/(2-p)
        assert p+b*(p-1) == b
        # The larger-coordinate diagonal coefficient is nonnegative
        # and never more than p*(p-1) times M**(p-2).
        for m in range(101):
            coeff = (p-1)*(p+b*(p-2)*F(m, 100))
            assert 0 <= coeff <= p*(p-1)
        for h in (1, 1.1, 12, 80):
            for low in (1, (h+1)/2, h):
                assert h**float(p-2) <= low**float(p-2)+1e-14
                assert h**float(p)+low**float(p) <= 2*(h**float(p)+float(b)*low*h**float(p-1))


def cutoffs():
    for i in range(101):
        for j in range(101):
            x, y = F(i, 33), F(j, 47)
            assert 8*x*y <= x*x+16*y*y
            assert (x+y)**2+(x-y)**2 == 2*x*x+2*y*y


def product():
    for t in range(30):
        for h in (8, 12, 18):
            for s in (-3., 0., 3.):
                r = exp(h)
                z = r*exp(s/2)*cexp(1j*t)
                w = r*exp(-s/2)*cexp(-1j*t)
                for y in (1+2j, -3+0.2j, -2j):
                    q = (z-y)*(w-y.conjugate())
                    assert abs(q-r*r) < 40*r
                    assert abs(csqrt(q)-r) < 40


if __name__ == "__main__":
    matching()
    cutoffs()
    product()
    print("99 powers, 10201 cutoff pairs and 810 translated products passed")
