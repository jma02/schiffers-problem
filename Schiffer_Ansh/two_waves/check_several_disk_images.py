"""Checks of the rational two-disk example and the incidence test."""
from fractions import Fraction as F
from cmath import exp, sqrt
from math import log, pi, cos
from itertools import product

pole, residue = F(1, 2), F(1, 100)
centers = (0, 6)
def physical(x):
    return x + residue/(x-pole)
def derivative(x):
    return 1 - residue/(x-pole)**2

assert residue / (1-pole)**2 == F(1, 25)
assert min(derivative(z) for z in centers) == F(24,25)
step = F(1, 5)
assert 1 + residue/(pole-step)**2 == F(10,9)
assert F(10,9)*step**2 < F(24,25)
neighbors = [a + 1/(pole-a) for a in centers]
assert neighbors == [2,F(64,11)]
assert all(abs(x-c) > 1 for c in centers for x in [neighbors[0]])
assert abs(neighbors[1]-6) < 1
assert physical(neighbors[0]) != physical(neighbors[1])
coeff = [-residue*derivative(x)/(pole-c)**2 for c,x in zip(centers,neighbors)]
assert max(map(abs,coeff)) <= F(1,25)
assert F(25,4)*F(1,25) < log(2)/2
# The second neighbor is in a deeper tile, so do not assume injectivity there.
for q in (F(1,2000),F(1,9),F(1,2)):
    assert 1+q/32+q/32 < (1-q/16)*(1+q/4)
    assert (1+q/4)*(1-F(3,2)*q) < 1-q
    for j in range(1, 700):
        assert cos(float(q)*j/100) < 1

# Recover the signed-direction ratio from two equalities (14).
for phi, theta, psi in product((0.2,1.3,-2.5), (0.3,0.95,pi), (0.1,0.6)):
    omega, zeta = exp(1j*phi), exp(1j*psi)
    d1, d2 = exp(1j*psi), exp(1j*(psi+theta))
    k, lam = 3, 1.7
    a = [1j*k*d.conjugate()/2 for d in (d1,d2)]
    kap = [lam**2*v**2*zeta**2/(4*omega) for v in a]
    assert abs(kap[0]/kap[1]-(d1.conjugate()/d2.conjugate())**2) < 1.e-13
    assert abs(abs(kap[0])-abs(kap[1])) < 1.e-13
    for v, b in zip(a,kap):
        for n in range(51):
            w = exp(2j*pi*n/51)
            assert abs(2*abs((sqrt(b*omega)*w).real) - lam*abs((v*zeta*w).real)) < 1.e-13
print("Two-disk rational map, cutoff, overlap, one-turn maximum and complex ratios passed.")
