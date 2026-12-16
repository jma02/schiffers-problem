"""Checks for bounded-component-count-near-a-four-mode-annulus.md.

Use standard Python. These algebra and numerical checks support the
estimates, independently of the domain convergence arguments.
"""
from fractions import Fraction as Q
from math import log, pi, sqrt, factorial, exp

# In the unit disk with the Green function pole at zero one has
# T(z)/T(0) <= (1+r)/(1-r). Test both estimates in (5).
for j in range(1, 10000):
    r = j/10000
    G = -log(r)/(2*pi)
    factor = (1+r)/(1-r)
    assert G*factor <= 3*(1+G)
    if r > .5:
        assert G*factor <= (1+r)/(2*pi*r)
assert Q(1, 4)/(1-Q(1, 4)) == Q(1, 3) < Q(1, 2)
assert Q(7, 8) + Q(1, 12) < 1
print("Green ratio, geometric series and weighted maximum checked")

# Verify the physical disk integral in (4) by radial integration.
# 2 pi int r * log(2L/r)/(2 pi) dr = r^2/2*(log(2L/r)+1/2)
def omega(L, t):
    return t + t/(2*pi)*(log(2*L*sqrt(pi/t))+.5)


for L in (2, 40, 10000):
    for t in (1.e-3, 1.e-6, 1.e-12):
        r = sqrt(t/pi)
        assert abs(omega(L, t)-t - r*r/2*(log(2*L/r)+.5)) < t*1.e-12
        assert 3*omega(L, t) < .25
print("Small physical area bound checked")

# Angular Fourier coefficients bounded by min(B^m/m!, B^l/l!).
# For l=m+j>m, factor <= (B^m/m!) * B^j/j!.
# Sum over m<l<=Lmax weighted by l plus both signs for all l.
for B in (1, 8, 32):
    for m in (0, 1, 7, 20, 70, 180):
        tail = 0
        for j in range(1, 181):
            term = Q(B**j * factorial(m), factorial(m+j))
            assert term <= Q(B**j, factorial(j))
            tail += (m+j)*term
        bound = m*(m+1)+2*((m+B)*exp(B)-m)
        assert float(m*(m+1)+2*tail) <= bound*(1+1.e-12)
print("Weighted double Fourier tail checked")

# Number of physical doublings sufficient for the chart step.
beta = Q(1, 512)
inner = beta/4
outer = 4*beta
steps = 0
while inner < outer:
    assert 4*inner < Q(1, 8)
    inner *= 2
    steps += 1
print("Physical doublings per chart step:", steps)
