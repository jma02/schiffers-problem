"""Exact margins for the centered enclosing disk of t+t²/4+t³/48."""

from fractions import Fraction as Q
from math import factorial


def bessel_sign(order, argument):
    """Sign after removing (x/2)^order, via two enclosing partial sums."""
    terms = [(-argument**2 / 4) ** i / (factorial(i) * factorial(order + i))
             for i in range(26)]
    assert argument**2 / (4 * 25 * (order + 25)) < 1
    sums = sum(terms[:25]), sum(terms)
    assert sums[0] * sums[1] > 0
    return 1 if sums[0] > 0 else -1


R = Q(61, 48)
j_lo, j_hi, j2_lo, j2_hi = map(Q, ['3.83', '3.84', '5.13', '5.14'])
for order, lower, upper in [(1, j_lo, j_hi), (2, j2_lo, j2_hi)]:
    assert bessel_sign(order, lower) == 1 and bessel_sign(order, upper) == -1
assert j_lo**2 / R**2 > 9 and j_hi**2 / R**2 < Q('9.2')
assert (j2_lo**2 - j_hi**2) / R**2 > Q('7.1')

# |u|=4 sqrt(3). Bound the inverse displacement, then the physical image.
ulo, uhi = Q('6.92'), Q('6.93')
assert ulo**2 < 48 < uhi**2
h = 1 / (ulo - 1)
assert h / (ulo * (ulo - h)) < Q(1, 180)
t_bound = Q('.15')
assert uhi / 48 + Q(1, 180) < t_bound
nonlinear = t_bound**2 / 4 + t_bound**3 / 48
assert t_bound + nonlinear < Q('.156')
assert Q(1, 8) - Q(1, 180) - nonlinear > Q('.113')
assert ulo / 96 - Q(1, 180) - nonlinear > Q('.05')
assert ulo / 48 - Q(2, 180) > Q('.133')
assert 1 - t_bound / 2 - t_bound**2 / 16 > Q('.92')
assert Q('.92') * Q('.133') > Q('.12')
assert uhi + 1 < 8

# C_mu <= log((1.30/.12)*8^4)/(2 pi), by deterministic cylinder sums.
assert R + Q('.156')**2 / R < Q('1.30')
x = 2 * Q('3.14') * Q('1.72')
assert sum(x**i / factorial(i) for i in range(50)) > Q('1.30') / Q('.12') * 8**4

# Parseval at j_11 bounds the radial normalization using five Fourier modes.
J3 = 4 / j_hi
J4 = 24 / j_hi**2 - 1
J5 = 192 / j_hi**3 - 12 / j_lo
assert min(J3, J4, J5) > 0
assert 3 + 2 * (J3**2 + J4**2 + J5**2) > 6
assert j_hi * Q('.156') / R < Q('.48')
assert Q(1, 2) - Q('.48')**2 / 16 > Q('.485')
c = 12 / (Q(22, 7) * R**2) * Q('.485')**2 * 9 * Q('.113')**2
assert c > Q(1, 16)
margin = Q('7.1') / (1 + 16 * Q('1.72') * (Q('7.1') + Q('9.2')))
assert margin > Q(1, 64)
print(f"c_x > {float(c):.8f}, eigenvalue margin > {float(margin):.8f} > 1/64")
