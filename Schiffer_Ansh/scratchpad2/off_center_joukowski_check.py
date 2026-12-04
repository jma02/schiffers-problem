"""Exact rational margins for the fixed crescent and its bounded-degree family."""

from fractions import Fraction as Q
from itertools import product


a = Q(3, 4)
root_b = Q(33, 50)
b = root_b**2
h = b / (1 - a**2)
m = h - a * (1 - h)
o = b / a
growth_parameter = a**2 + b
inner_radius = m**2 / a
outer_radius = 1 / a

assert h < 1 and a * (1 - h) + h < 1
assert m == Q(".9924") and o == Q(".5808")
assert -Q(".752") < -1 + b / (1 + a) < 1 - b / (1 - a) < -Q(".742")
assert (a - o) / (2 * root_b) > Q(".12")
assert Q(".12") / (1 + Q(".12") ** 2) > Q(".1")
angle = Q(".18")
assert 1 - angle**2 / 2 + angle**4 / 24 < m**2
assert 9 * 2 * angle < Q("3.14") + Q(".2")
assert (inner_radius - (a - o)) / 2 > Q(".5719")

corner_bounds = [
    a * (x + y) / (growth_parameter + x * y)
    for x, y in product((m, Q(1)), repeat=2)
]
assert max(corner_bounds) < Q(".75072")
assert a**2 / growth_parameter > Q(".75071") ** 2
assert outer_radius - inner_radius + Q(".00004") / a < Q(".0203")
assert inner_radius > 1
assert (Q("3.1415") / (outer_radius - inner_radius)) ** 2 - Q(1, 4) > Q("155.5") ** 2

smallest_m = 1 - Q(7, 32)
smallest_a2_plus_b = 1 - Q(7, 16) / 8
assert smallest_m > Q(".78") and smallest_a2_plus_b > Q(".945")
assert smallest_a2_plus_b > Q(".97") ** 2
assert a * Q(7, 4) ** 2 / (Q(".97") * (Q(".945") + Q(".78") ** 2)) < Q("1.54")
assert a / Q(".97") + Q("1.54") / 64 < Q(".80")
assert Q(14, 3) + Q("6.16") / (8 * a) < 6

print("Minimum Hausdorff distance to convex sets:", float((inner_radius - (a - o)) / 2))
print("Maximum half-angle cosine at the four corners:", float(max(corner_bounds)))
print("Upper bound on the miss distance:", float(outer_radius - inner_radius + Q(".00004") / a))
print("All fixed and uniform rational margins passed.")
