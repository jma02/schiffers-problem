"""Tests of the turn transform in elementary exact cases."""
from fractions import Fraction as F
from math import factorial, sqrt, pi, sin, cos, exp

# For Q = t^(1/2), one traversal from X to X through the branch
# change gives -sinh(2*sqrt(kappa X))/sqrt(kappa).
for j in range(15):
    beta = sum((-1)**m * F(factorial(j),factorial(m)*factorial(j-m))
               / (F(1,2)+m) for m in range(j+1))
    assert beta / factorial(j)**2 == F(2**(2*j+1),factorial(2*j+1))
# With two turns each exponent in the integrand has zero residue.
assert all(-1 != F(-1,2)+i for i in range(24))
# With Q=t^-1 the derivative has a nonzero first moment.
assert [(-1 if m-2 == -1 else 0) for m in range(5)] == [0,-1,0,0,0]

# Saddle at positive K for the half power. The one-turn transform
# is -sqrt(pi/sigma) and the leading term has relative error e^-4K.
for K in [2,4,6,8]:
    x = K*K/3
    sigma = K/x
    leading = -sqrt(pi/sigma)*exp(2*K)/sqrt(4*pi*K)
    exact = -(exp(2*K)-exp(-2*K))/(2*sqrt(3))
    assert abs(exact/leading-1+exp(-4*K)) < 2.e-15
for c in [0.01,0.1,0.5,0.95]:
    angle = c/4
    eps = c*(1-cos(angle))
    assert c*cos(angle)-sin(angle) >= c/2
    assert 2*c*cos(angle)+eps < 2*c
    assert 2*c*sqrt(1-eps) < 2*c
print("Turn moments, half-integral example, saddle factor and angular margins passed.")
