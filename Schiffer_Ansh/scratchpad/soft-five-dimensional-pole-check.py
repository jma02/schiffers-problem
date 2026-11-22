"""Check the 5D Helmholtz modulus bound and its exact radial source normalization."""
from fractions import Fraction
from math import pi, cos, sin, sqrt
import numpy as np


def zero(index):
    a, b = index*pi, (index+.5)*pi
    initial = sin(a)-a*cos(a)
    for _ in range(55):
        m = (a+b)/2
        if (sin(m)-m*cos(m))*initial > 0:
            a = m
        else:
            b = m
    return (a+b)/2


for i in range(1,301):
    x = Fraction(i,41)
    # With x=(kr)^2 this polynomial proves the uniform sharp prefactor.
    assert 4*(1+x)**3-27*x == (2*x-1)**2*(x+4)
assert 4*(1+Fraction(1,2))**3 == 27*Fraction(1,2)
nodes, weights = np.polynomial.legendre.leggauss(48)
for idx in (1,2,5,12):
    a,b = zero(idx),zero(idx+1)
    r = (a+b+(b-a)*nodes)/2
    amplitude = abs(3*(np.sin(r)-r*np.cos(r))/r**3)
    shell_weights = (8*pi*pi/3)*(b-a)/2*weights*r**4
    sharp = r/(8*pi*pi*(1+r*r)**1.5)
    exact_pole = np.dot(shell_weights,amplitude*sharp)
    mass = np.dot(shell_weights,amplitude)
    assert abs(exact_pole-2) < 5e-13, (idx,exact_pole)
    assert mass > 24*sqrt(3)*pi*pi
    print(f"5D shell {idx}: central pole={exact_pole:.12f}, "
          f"mass/(24 sqrt(3) pi^2)={mass/(24*sqrt(3)*pi*pi):.7f}")
