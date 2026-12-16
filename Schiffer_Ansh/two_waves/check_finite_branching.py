"""Tests for finite-branching-for-rational-exteriors.md. Standard library."""
from cmath import exp, pi, sin, sqrt
from math import log, isclose
from fractions import Fraction as Q


def sample_wall():
    assert pi-2 > 1.05
    # Choose a square-root branch by rotating the argument by pi before
    # taking the principal square root. The real part of -sin(z-2) is
    # positive for |z| <= 1.05.
    for j in range(256):
        z = 1.05*exp(2j*pi*j/256)
        x = 1j*sqrt(-sin(z-2))
        assert (-sin(z-2)).real > 0
        assert abs(x*x-sin(z-2)) < 1e-12
        assert abs((z+0.001*x-z)**2-1e-6*sin(z-2)) < 1e-15


def powers():
    assert Q(7,4)+Q(1,10) < 2
    assert Q(3,4) > max(Q(1,10), Q(1,2))
    for l in range(2, 20):
        m = 1e12
        roots = [1j*m, -1j/m] + [1j]*(l-2)
        product = 1
        for v in roots:
            product *= v
        assert abs(product) == 1
        for k in range(l):
            roots[k] += (-1)**k*m**0.75/2
        s2 = sum(v**2 for v in roots)
        assert s2.real <= 2*l*m**1.5-m**2
        assert abs(s2.imag) <= 2*l*m**1.75
        # Complex squares cancel after a quarter turn, when one of
        # the roots already has a large real part.
        assert (1j*m)**2 + m*m == 0


def area():
    # All l inverse branches w_i(v) = exp(2 pi i i/l) v^(-1/l).
    # Their summed squared derivative is D(v) = |v|^(-2-2/l)/l.
    # This models finite multiplicity over a small target disk.
    for l in range(1, 11):
        for r in (8., 256., 65536.):
            d = r**(-2-2/l)/l
            total_area = pi*r**(-2/l)
            assert isclose(2*pi*r**2*d, 2*total_area/l)
            # The exact integral of D over the dyadic shells telescopes.
            cumulative = 0
            for j in range(500):
                shell = r*2**j
                cumulative += pi*(shell**(-2/l)-(2*shell)**(-2/l))
            assert isclose(cumulative, total_area, rel_tol=1e-12)
            circle_length = 2*pi*r**(-1/l)/l
            assert circle_length <= 2*pi*r*d**0.5+1e-12
            ray_length = r**(-1/l)
            assert ray_length <= (log(2)*total_area/(2*pi))**0.5/(1-2**(-1/l))


if __name__ == "__main__":
    sample_wall()
    powers()
    area()
    print("256 wall samples, 18 power sums and 30 length/area cases passed")
