"""Coefficient and barrier tests for rational-exteriors-against-natural-boundaries.md."""
from cmath import exp, pi
from fractions import Fraction as Q
from math import sin, log
import numpy as np


def rate_tests():
    for n in range(1, 151):
        eps = Q(1, 100*n*n)
        for j in range(1, n+1):
            rate = Q(1, j)
            assert rate-4*eps > max(eps, (rate+eps)/2)
            assert Q(1, n*n) > 4*eps


def root_tests():
    # f(v) = v^m / product(v-p_j) has a zero of order m at v=0,
    # a simple pole at infinity, and distinct simple noncentral poles.
    # For small p_j the exterior divided-difference condition also holds.
    for m in range(2, 7):
        poles = [0.005*exp(2j*pi*j/(m-1)) for j in range(m-1)]
        den = np.poly1d(np.poly(poles))
        numer = np.poly1d([1]+[0]*m)
        for j in range(1, m+1):
            # Use all m local roots to select j continuous ones in a small sector.
            previous = None
            for angle in (0, 0.0001):
                small = 1e-6*exp(1j*angle)
                z = small**m/den(0)
                roots = list((numer-z*den).r)
                chosen = []
                for k in range(j):
                    target = small*exp(2j*pi*k/m)
                    x = min(roots, key=lambda v: abs(v-target))
                    roots.remove(x)
                    chosen.append(x)
                    assert abs(x/target-1) < 0.001
                product = np.prod(chosen)
                fstar = lambda x: (numer(x.conjugate())/den(x.conjugate())).conjugate()
                t = fstar(1/chosen[0])
                if previous is not None:
                    p0, t0 = previous
                    assert abs((t/t0)*(product/p0)**(1/j)-1) < 1e-7
                previous = product, t


def barriers():
    theta1, theta2, r0 = 0.4, 1.8, 0.36
    nu = pi/(theta2-theta1)
    def b(r, theta):
        return (r**nu-r0**(2*nu)*r**(-nu))*sin(nu*(theta-theta1))
    for j in range(1, 40):
        r = r0+(1-r0)*j/40
        for k in range(1, 40):
            theta = theta1+(theta2-theta1)*k/40
            w = r*exp(1j*theta)
            value = b(r, theta)
            assert 0 < value < 1
            assert abs(b(r0, theta))+abs(b(r, theta1))+abs(b(r, theta2)) < 1e-13
            # Check the holomorphic representation of the harmonic function.
            z = w*exp(-1j*theta1)
            assert abs((z**nu+r0**(2*nu)*z**(-nu)).imag-value) < 1e-13
            assert log(2/abs(w-exp(1j*theta1))) > 0


if __name__ == "__main__":
    rate_tests()
    root_tests()
    barriers()
    print("11325 rate pairs, 20 multiple-root cases and 1521 sector points passed")
