"""Rational final comparison for the geometric trial at the 3D radius 0.376."""

from fractions import Fraction as F
from math import factorial


def log_lower(x):
    y = (x - 1) / (x + 1)
    return 2*sum(y**(2*j+1)/(2*j+1) for j in range(14))


kappa = F(376, 1000)
base = F(3635, 10000)
alpha = F(115714, 100000)
assert alpha**2 > F(1123, 1000)**2 + F(279, 1000)**2
cos_lower = 1 - (F(22, 7)/64)**2/2
wall_error = F(4321, 10000)/cos_lower + 2*alpha*(kappa-base)
L = 1 + 2*kappa + 4*kappa**2/3
M = F(204283, 100000)
assert M*log_lower(M) > 2*kappa*L
Q_lower = F(3957, 1000)
assert F(12599, 10000)**3 < 2
assert F(12599, 10000)*F(223, 71) > Q_lower
t = kappa/Q_lower
D = 1-F(10972, 10000)*kappa*L
assert D > 0
u = kappa*L/(M*t)
exp_lower = sum((-u)**j/factorial(j) for j in range(32))
assert exp_lower > 0
upper = alpha*t + wall_error*M*t*(2-exp_lower)/D
assert upper < F(998, 1000)
print("3D shifted trial plus two screening masses, upper modulus", float(upper))
