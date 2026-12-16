"""Elementary tests for the estimates in planar-doubling-along-fluid-paths.md.
Python 3. Only the argument in the note proves the theorem.
"""

from fractions import Fraction as F


def check_graph(M, P, k_d):
    # For radius a the indicated rectangle has area a^2/(16*(1+M)).
    # Lower bound for the fraction of a disk using pi < 4.
    alpha = F(1, 64*(1+M))
    eta = F(1, 2)
    while (1-eta)**P <= 1-alpha+(k_d*eta)**2/8:
        eta /= 2
    assert (1-eta)**(-P)*(1-alpha+(k_d*eta)**2/8) < 1
    assert F(1, 4)+F(M, 8*(1+M)) < F(1, 2)
    assert F(1, 8*(1+M))**2+F(3, 4)**2 < 1
    fraction = F(1, 16*(1+M))
    assert 4*fraction*(1+M) < 1
    assert fraction+(1-fraction)*fraction <= 2*fraction
    return eta


def check_high_modes(m):
    # The free local Helmholtz fields J_m(r) cos(m theta) have
    # unbounded doubling as m increases. On 0 <= r <= 1 the alternating
    # Bessel series is between its first two partial sums. The leading
    # term on 0 <= r <= 1/2 is at most 2^(-m) times its value at 1.
    lower = 2**m*(1-F(1, 4*(m+1)))
    assert lower > 2**(m-1)
    # On r=1 the angular trace has 2m critical points.
    return lower


if __name__ == "__main__":
    for slope in (0, 1, 10, 100):
        print("slope", slope, "eta", check_graph(slope, 500, 20))
    for order in (1, 4, 16, 64):
        print("order", order, "doubling at least", check_high_modes(order))
