"""Scale, product and normalized angular integral checks for the ratio circle."""
from math import pi, exp, sin, sqrt
from cmath import exp as cexp, sqrt as csqrt
from fractions import Fraction

for R in [500, 1000, 3000, 6000]:
    assert 2*exp(-.02*R) < .01
    assert exp(-.38*R) < 1e-20  # ratio-variation bound divided by sqrt(K)

for j in range(301):
    c = Fraction(j, 900)
    assert ((1+c)/(1-c) < 2) == (c < Fraction(1, 3))

# A product with many zeros in a disk. Choose the largest remaining
# radial interval, checking the elementary product bound along its circle.
d = .1
zeros = [.13*cexp(.5j*k) for k in range(10)]+[.18, .19, .21, -.25]
radii = sorted([d,2*d]+[abs(w) for w in zeros if d<abs(w)<2*d])
gap, radius = max((b-a,(a+b)/2) for a,b in zip(radii,radii[1:]))
assert gap >= d/(1+len(zeros))
for j in range(12):
    p = radius*cexp(2j*pi*j/12)
    assert min(abs(p-z) for z in zeros) >= gap/2-1e-15
    for theta in [-.003, .001]:
        product, bound = 1, 0
        for z in zeros:
            u = 1j*theta/(p-z)
            product *= 1+u
            bound += abs(u)
        assert abs(product-1)<=exp(bound)-1

for angle in [0, .02, -.03]:
    K = 1e8
    phase = cexp(1j*angle)
    n = 4000
    T = K*phase
    mass = 0
    for j in range(n):
        t = -10+(j+.5)*20/n
        theta = t/sqrt(K)
        mass += cexp(-2*T*sin(theta/2)**2+1j*K**.12*theta)
    mass *= csqrt(phase/(2*pi))*20/n
    assert abs(mass-1)<1e-5
print("301 density comparisons, radius and product checks, and 3 angular integrals passed.")
