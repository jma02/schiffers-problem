"""Exact rational enclosure and numerical margins for the cubic third-level gap."""

from fractions import Fraction as Q
from math import factorial


def bessel_interval(order, s, terms=13):
    """Enclose J_order(s) by successive alternating-series partial sums."""
    x = s**2 / 4
    term = (s / 2) ** order / factorial(order)
    total = term
    for j in range(1, terms + 1):
        term *= -x / (j * (order + j))
        total += term
    assert x < (terms + 1) * (order + terms + 1)
    alternate = total - term * x / ((terms + 1) * (order + terms + 1))
    return min(total, alternate), max(total, alternate)


eps = Q(1, 10**6)
b = 1 / eps
h = 3 * eps**2
radius = 1 - h
assert bessel_interval(1, Q("3.80"))[0] > 0
assert bessel_interval(1, Q("3.84"))[1] < 0
# J_2(s)>0 for 0<s<=3.85 by the order-two lower polynomial below.
# Thus J_1(s)/s is strictly decreasing there, proving this is the first zero.
assert bessel_interval(0, Q("3.82"))[1] + Q(".03") < -Q(1, 3)
assert Q("3.80") * radius / (1 + h) > Q("3.79")
assert Q("3.84") / radius < Q("3.85")
assert (Q("3.84") / radius) ** 2 < 15
assert 8 * Q("3.14") ** 2 / Q("2.01") ** 2 > 19
assert 1 - Q(15, 19) > Q(".2")

assert 3 * Q(1, 3) * (1 - eps) ** 2 * (1 - 2 * eps**2) > Q(".9")
assert (Q("1.73") * b - 2) / (2 * b + 1) ** 2 > 1 / (10 * b)
assert Q(".9") / (10 * 3**8) > Q(1, 10**5)
assert 2 * (1 + h) * 10**59 < Q(5, 2) ** 180
assert Q("1.73") ** 2 < 3 and Q("1.73") * b - 1 > b
assert eps / (Q("1.73") * b * (Q("1.73") * b - eps)) < eps**3
assert Q("1.59") ** 2 > Q(9, 4) + Q(1, 12)
assert Q("1.59") * eps + 3 * eps**3 < Q("1.6") * eps

assert 15**2 * (1 + h) ** 2 < 10**2 * 2 * Q("3.14")
assert 15 * 10 * 2 * h * Q("2.01") / 2 < 1000 * eps**2
assert 100 * 4 * Q("3.142") * h < (62 * eps) ** 2
x = Q("3.71")
assert Q("3.85") ** 2 / 4 < x
assert 1 - x / 4 > Q(1, 20)
assert 1 - x / 3 + x**2 / 24 - x**3 / 360 > Q(1, 20)
# The derivative -1/3 + x/12 - x^2/120 is always negative.
assert 10**2 - 4 * 40 < 0

assert 20**2 * Q("3.142") < 36**2
assert 1 - 62 * eps - 36 * 1000 * eps**2 > Q(".8")
ratio = Q("1.6") * eps / radius
assert 3 + 40 * ratio**2 / (1 - ratio) < 4
assert 3 + Q("1.6") ** 3 * Q("3.85") ** 2 / 8 < 12
assert (eps / 4 - 12 * eps**3) * Q(".4") - 4000 * eps**2 > eps / 16
gap_floor = Q(".2") * (eps / 16) ** 2 / 31
assert gap_floor > Q(1, 10**17)
assert (2 * Q("3.85") + Q(1, 10**18)) * Q(1, 10**18) < gap_floor

largest_eps = Q(1, 10**5)
assert (Q(1, 4) - 12 * largest_eps**2) * Q(".4") - 4000 * largest_eps > Q(1, 20)
assert Q(".2") / (400 * Q("2.1")) > Q(1, 5000)
assert 11 < 4 * Q("3.14")
assert Q(".8") ** 2 * Q("3.14") / (4 * 4**4) * 25**2 > 1
assert 50 + 4000 * largest_eps < 76
assert 2 * 76**2 < 120**2
assert 15 * 2 * Q("3.142") * Q(".1") ** 2 < 1
assert 14 * 200 / Q(1000) < 5
assert 14 * 28800 / Q(".99") < 500000

print("Certified gain in the third Dirichlet eigenvalue exceeds", float(gap_floor))
print("Certified frequency gain exceeds 1e-18.")
print("All Bessel and rational margins passed.")
