"""Rational constants for the two angular constraints in a planar convex parallel layer."""

from fractions import Fraction as F
from math import ceil, factorial, isqrt


def coefficients(x, order):
    return [(-x*x/4)**i / factorial(i)**2 for i in range(order + 1)]


def squared_moment(poly, power):
    return sum(a*b / (power + 2*i + 2*j + 1)
               for i, a in enumerate(poly) for j, b in enumerate(poly))


def well_check(gamma, alpha, e, c, cuts, pi_high):
    scale = 10**8
    root = F(1 + isqrt(ceil(gamma*c*scale**2)), scale)
    z = pi_high*root/cuts
    assert z < 1
    sin_upper = z - z**3/6 + z**5/120
    cos_lower = 1 - z**2/2 + z**4/24 - z**6/720
    assert cos_lower > 0
    assert gamma*e**2*sin_upper**2 < (alpha-gamma)*c*cos_lower**2


def certify():
    low, high = F(24048255, 10**7), F(24048256, 10**7)
    # Odd and even Taylor truncations enclose J0 after the linear-in-x² term.
    assert sum(coefficients(low, 11)) > 0 and sum(coefficients(high, 10)) < 0
    assert high**2 < 8  # J1(x) >= (x/2)(1-x²/8) up to sqrt(8).
    poly = coefficients(low, 10)
    error = 2*(high-low) + abs(coefficients(low, 11)[-1])
    # J0 is between zero and one on [0,j01], and |J0'| <= x/2 < 2 here.
    squared_error = error * (2 + error)
    mass = squared_moment(poly, 1) - squared_error / 2
    assert mass > 0
    e, c = F(17, 40), F(11, 50)
    for power, upper in ((2, e), (3, c)):
        assert squared_moment(poly, power) + squared_error/(power+1) < upper*mass
    gamma = F(8, 5)
    pi_low, pi_high = F(31415, 10000), F(22, 7)
    alpha = pi_low**2-high**2
    assert 8-high**2 > gamma and alpha > gamma
    well_check(gamma, alpha, e, c, 2, pi_high)
    # J1 stays positive to pi: 1-z/2+z²/12-z³/144 decreases to a
    # positive value at 5/2, and pi²/4 < 5/2. Hence j02 > pi.
    bound = F(5, 2)
    assert pi_high**2/4 < bound
    assert 1 - bound/2 + bound**2/12 - bound**3/144 > 0
    for height, cuts in ((F(299, 100), 5), (F(3), 6), (F(31, 10), 11)):
        well_check(height**2 - low**2, alpha, e, c, cuts, pi_high)
    assert low**2 + gamma > F(2717, 1000)**2
    print("Convex layer: h² lambda_3 >= j01² + 8/5 > 2.717²")
    print("At kh = 2.99, 3, 3.1, spectral counts through k² are at most 5, 6, 11.")


if __name__ == "__main__":
    certify()
