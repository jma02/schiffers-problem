"""Rational lower bound for the normal derivative test. Python 3, no packages."""
from fractions import Fraction as Q
from math import factorial, isqrt

H = Q(249, 100)
c = Q(99, 100)
unit = 10**11


def atan_ends(x):
    lo = sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(12))
    return lo, lo+x**25/25


a, b = atan_ends(Q(1, 5))
d, e = atan_ends(Q(1, 239))
pl, ph = Q(31415926535, unit//10), Q(31415926536, unit//10)
assert pl < 16*a-4*e < 16*b-4*d < ph  # Machin's formula
# q=R log(R/s) at R-s=2.4 is decreasing with s. Alternating log series.
x = Q(12, 5)/34
assert (34+Q(12, 5))*(x-x**2/2+x**3/3) < H
# For |z| <= pi/(2c), the phase derivative is at least c.
assert Q(1, 20)-Q(1, 20)**3/6 > ph/68
assert 1-(Q(1, 20)+ph/(68*c))**2/2 > c
# On this range of H the cosine is negative and sine is positive.
coslo = sum((-1)**i*H**(2*i)/factorial(2*i) for i in range(12))
sinlo = sum((-1)**i*H**(2*i+1)/factorial(2*i+1) for i in range(12))
assert coslo < 0 < sinlo
bound = coslo/sinlo


def down(t):
    return Q(t*unit//1, unit)


def exp_minus_upper(t):
    return 1/sum(t**k/factorial(k) for k in range(17))


for j in range(1, 121):
    al, ah = j*pl/H, j*ph/H
    l = Q(isqrt(((al**2-1)*unit**2)//1), unit)
    h = Q(isqrt(((ah**2-1)*unit**2)//1)+1, unit)
    assert 0 < l**2 <= al**2-1 < ah**2-1 < h**2
    integral = ((1-exp_minus_upper(l*3*pl/2))/h
                - (h+c*exp_minus_upper(l*pl/(2*c)))/(l*l+c*c))
    assert integral > 0
    bound += down(2*al**2/(H*h)*integral)

print("Lower bound from 120 terms, rounded down:", down(bound))
assert bound > Q(4, 1000)
