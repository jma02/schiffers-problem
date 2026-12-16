"""Checks for rational-exteriors-and-disconnected-singularities.md. Requires NumPy."""
from cmath import exp, pi
from itertools import combinations
from math import log, prod
import numpy as np


def inverse_lists():
    # v + b + sum c/(v-p) = Z
    poles = [0.15+0.2j, -0.25, 0.45j]
    residues = [0.01j, -0.012, 0.015+0.01j]
    b = 0.3-0.2j
    assert sum(abs(c)/(1-abs(p))**2 for c, p in zip(residues, poles)) < 1
    den = np.poly1d(np.poly(poles))
    count = 0
    for power in (3, 4, 5, 6):
        for j in range(17):
            z = exp(2j*pi*j/17)*10**power
            poly = np.poly1d([1, b-z])*den
            for i, c in enumerate(residues):
                poly += np.poly1d(np.poly(poles[:i]+poles[i+1:]))*c
            roots = list(poly.r)
            large = max(roots, key=abs)
            roots.remove(large)
            assert abs(large-z+b) < 0.1/abs(z)
            for l in range(1, 5):
                for subset in combinations([large]+roots, l):
                    product = prod(subset)
                    assert np.max(abs(np.poly(subset))) < 100*(1+abs(product))
                    if large in subset:
                        remaining = [min(poles, key=lambda p: abs(p-x))
                                     for x in subset if x != large]
                        assert abs(product/prod(remaining)-z) < 1
                    else:
                        assert abs(product) < 1
                    count += 1
    return count


def cut_check():
    base = 1.2-0.3j
    ray = exp(0.47j)

    def product(roots):
        return prod(x-base-ray**2*(y-base).conjugate()
                    for x in roots for y in roots)

    roots = [2+1j, -0.1-0.05j, 0.2+0.4j]
    assert abs(product(roots)-product(roots[::-1])) < 1e-9
    assert abs(product(roots)) > 1e-4
    roots[1] = base+1.7*ray
    assert abs(product(roots)) < 1e-10
    # Radial paths crossing the positive real axis in the prescribed direction.
    for degree in range(1, 40):
        for offset in (1., 2., 4.):
            value = base + ray*offset**degree
            assert abs(value-base-ray**2*(value-base).conjugate()) < 1e-10*abs(value)


def maxima():
    # P_0(w)=exp(w). At w=r choose the direction for which the real part
    # of the incident exponent vanishes at the maximum point.
    for h in (3, 5, 10, 20, 40, 60, 120):
        assert h*exp(1/h**2).real <= h+1
        x = h*exp(1j*h**-6)
        assert abs((1j*exp(x-h)).real) > 0.5*h**-6
    # An annular Jensen count on products of linear factors.
    for h in range(8, 120):
        r = h
        radii = [2+(r-2)*j/(h*h) for j in range(h*h+1)]
        delta = 1/(2*h*h)
        excess = sum(log(r/x)+delta for x in radii)
        assert len(radii) <= 2*h*h*excess


if __name__ == "__main__":
    print(inverse_lists(), "inverse lists tested")
    cut_check()
    maxima()
    print("Cut, angular variation and annular Jensen checks passed")
