"""Rational margins in the m=3, b=6 reflection-limit Dirichlet estimate."""

from fractions import Fraction as Q


inner = Q(".82")
outer = Q("1.18")
diameter = 2 * outer
pi_floor = Q("3.14")
assert 1 - Q(19, 108) > inner and 1 + Q(19, 108) < outer
assert Q(110, 19) / inner**2 < Q("8.62")
assert 5 * pi_floor**2 / diameter**2 > Q("8.84")
assert 1 - Q("8.62") / Q("8.84") > Q(".02")
assert 2 / (Q("8.62") * diameter) > Q(".09")
assert 4 * outer**2 * Q(".4") ** 2 < 1
assert 1 / (6 * Q("1.732") - 1) < Q(".107")
assert Q("1.732") ** 2 < 3
r = Q(".107")
assert r + r**2 / 6 + r**3 / 108 < Q(".11")
assert 30 * Q(".045") > outer + Q(".11")
assert Q(".4") / 5**30 > Q(1, 10**22)

lower_ratio = Q(75, 108) * Q(17, 18)
capacity_floor = lower_ratio * (6 * Q("1.732") - 2) / 13**6
assert capacity_floor > Q(1, 10**6)
# Since exp(1)>5/2, exp(6 pi)>exp(18)>(5/2)^18>2.36e6.
assert Q(5, 2) ** 18 > 2 * outer * 10**6
ground_gap_floor = Q(".02") * Q(1, 10**44) / 4
assert ground_gap_floor > Q(1, 10**47)

print("Logarithmic capacity exceeds", float(capacity_floor))
print("Ground eigenvalue gain exceeds", float(ground_gap_floor))
print("All rational margins passed.")
