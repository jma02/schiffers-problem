"""Finite consistency checks for the two-wave Laurent proof. Standard library."""
from itertools import product
from math import pi, exp, isclose, log
from cmath import exp as cexp

# The transition uses varphi = arg(XY) - pi - theta.
L = 10**7
angle = pi + 1/8
assert angle**2 + (1/8)**2 < 12
assert 2*angle + 4*angle**2/L < 10
assert (16*angle/L + 10*angle**2/L**2) < 1e-4
assert pi*(10**6 + 12)/L < 1
assert 280/L + 8.1e7/L**2 < 1e-3

# Simulate mutually singular positive and negative parts on three atoms.
# First atom is the singular part of H. The bounded constant in h is zero here.
for a, b, c, d in product(range(8), repeat=4):
    h_measure = [a, 0, 0]
    j_measure = [a+b, c, -d]
    total = [x+y for x,y in zip(h_measure, j_measure)]
    pos = sum(max(s, 0) for s in total)
    neg = sum(max(-s, 0) for s in total)
    assert pos >= 2*a and pos == sum(total)+neg
    err = neg - max(-sum(total), 0)
    assert 2*a <= max(sum(total), 0)+err
for h, j in product(range(-50,51), repeat=2):
    first = 2*h-max(h+j, 0)
    second = -2*j-max(-h-j, 0)
    assert (first if h+j >= 0 else second) == h-j
    assert h-j <= max(first, second)
    assert max(-j,0) <= max(h,0) + max(-j-h,0)

# The second radius may be below or above one. Compute the top Fourier
# coefficient independently by discrete integration of |w f'(w)|^2.
a = 1.6 - 0.4j
k = 3.1
for m, r in product(range(2,10), [0.72,1.3]):
    b = [0]+[(1+0.1j*n)/(15*n*n) for n in range(1,m+1)]
    base = min(1,r)
    for s in [0,0.13,0.39]:
        radius = base*exp(s)
        def weighted(t):
            w = radius*cexp(1j*t)
            deriv = a*w-sum(n*b[n]*w**(-n) for n in range(1,m+1))
            return k*k*abs(deriv)**2*cexp(-1j*(m+1)*t)
        observed = sum(weighted(2*pi*i/128) for i in range(128))/128
        expected = -k*k*a*m*b[m].conjugate()*base**(1-m)*exp(-(m-1)*s)
        assert abs(observed-expected) < 2e-12
    assert isclose(base*exp(abs(log(r))),max(r,1))
print("Laurent levels: angular constants, signed measures, reflection, Fourier rescaling passed")
