"""Checks for the several-branch estimates. The analytic conclusions are in the proof."""
from fractions import Fraction as F
from math import factorial, pi
from cmath import exp


def coefficients(roots):
    a = [1]
    for z in roots:
        a = [v-z*w for v, w in zip(a+[0], [0]+a)]
    return a


for slopes in [[1, 1, 3], [1, 2, 3, 4, 8], [3]*7]:
    # The reciprocal sum is the logarithmic derivative of the slope polynomial.
    p = coefficients([-b for b in slopes])
    for r in [F(1, 9), F(2), F(15)]:
        val, derivative = F(1), F(0)
        for t in p[1:]:
            derivative, val = derivative*r+val, val*r+t
        assert derivative/val == sum(1/(r+b) for b in slopes)

# For a fixed total p, sum 1/prod(p_j!) over all ordered compositions.
mass = [F(1)]
for p in range(1, 60):
    mass.append(sum(mass[p-j]/factorial(j) for j in range(1, p+1)))
    assert mass[-1] <= 2**(p-1)

for n in range(2, 14):
    # Each root of (x-a)^n=tau has a different label after tau makes one turn.
    a = .5+.27j
    for phase in [-.41, .2, 1.4]:
        roots = [a+.61*exp(1j*(phase+2*pi*j)/n) for j in range(n+1)]
        p = coefficients(roots[:-1])
        rotated = coefficients(roots[1:])
        assert abs(roots[0]-roots[1]) > .1
        assert max(abs(x-y) for x, y in zip(p, rotated)) < 1e-10
print("Reciprocal sums, 59 ordered length bounds and 36 cyclic root tests passed.")
