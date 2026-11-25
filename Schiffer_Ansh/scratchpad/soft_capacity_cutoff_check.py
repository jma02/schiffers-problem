"""Verify the explicit dimension-three, sound-soft capacity cutoff with fractions."""
from fractions import Fraction
from math import factorial


def exp_minus_lower(x, degree):
    """Taylor's theorem gives this lower bound for odd degree and x >= 0."""
    assert x >= 0 and degree % 2 == 1
    return sum((-x) ** j / factorial(j) for j in range(degree + 1))


kappa = Fraction(3268, 10000)
q_lower = Fraction(3957, 1000)
cube_root_lower = Fraction(12599, 10000)
archimedes_pi_lower = Fraction(223, 71)
assert cube_root_lower ** 3 < 2
assert archimedes_pi_lower * cube_root_lower > q_lower

# (2 - exp(-q)) / q decreases on q > 0 since (q + 1)exp(-q) < 1.
upper = 3 * (1 - exp_minus_lower(kappa, 9)) + (
    kappa * (2 - exp_minus_lower(q_lower, 23)) / q_lower
)
assert upper < Fraction(99992, 100000)
print(f"kappa = {kappa}; the rigorous upper bound for B_1 is below 0.99992.")
