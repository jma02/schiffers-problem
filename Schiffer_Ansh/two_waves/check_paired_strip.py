"""Checks for the two angular cutoffs in the one-wave lift argument."""
from math import cos, pi, sin
from fractions import Fraction as F


def constants():
    e = F(1, 10**8)
    # Small chi. Complete the square in |grad s|.
    assert 9*F(1, 10**5)-F(1, 10**6) >= F(8, 10**5)
    assert (140*e)**2/(4*F(8, 10**5)) < F(1, 10**6)
    # Large chi. The negative coefficient is bounded using chi >= 1/4.
    assert 4*20*F(2, 10**5)+F(1, 10**6) < F(2, 1000)
    assert (100+280)*e+F(2, 1000) < F(1, 100)
    assert 7*F(2, 10**5) < 1
    assert 3*F(1, 100) < 1


def cutoffs():
    for j in range(2001):
        x = j/2000
        chi = sin(pi*x)**2
        cp = pi*sin(2*pi*x)
        cpp = 2*pi*pi*cos(2*pi*x)
        assert abs(cp) <= 7*chi**0.5+1e-12
        assert cpp >= -20
        if chi <= 0.25:
            assert cpp >= 9
        r = sin(pi*x/2)**2
        rp = pi*sin(pi*x)/2
        rpp = pi*pi*cos(pi*x)/2
        assert abs(rp) <= 4*r**0.5+1e-12 and rpp >= -10*r
        phip = 1e-6*(x/2-sin(2*pi*x)/(4*pi))
        assert 1-abs(cp)*2e-5+phip > 0
        phi = 1e-6*(x*x/4+(cos(2*pi*x)-1)/(8*pi*pi))
        assert phi >= -1e-15
        if j == 2000:
            assert abs(phip-5e-7) < 1e-15
            assert abs(phi-2.5e-7) < 1e-15


if __name__ == "__main__":
    constants()
    cutoffs()
    print("Transition bounds, 2001 angular cutoffs and the affine tail passed")
