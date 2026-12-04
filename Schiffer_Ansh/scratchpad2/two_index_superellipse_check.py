"""Rational enclosure of the strict rectangle counts in the 64th-power oval."""

from fractions import Fraction as Q


horizontal = Q(13, 10)
alpha_floor = Q(989, 1000)
cut = Q(19, 20)
k_low, k_high = Q("8.54"), Q("8.56")
pi_low, pi_high = Q("3.14159"), Q("3.14160")
assert 2 * alpha_floor**64 < 1


def rows(scale, wanted):
    least_k = k_low * scale * alpha_floor
    greatest_k = k_high * scale
    for m, count in enumerate(wanted, start=1):
        if count:
            assert pi_high**2 * ((count / horizontal) ** 2 + m**2) < 4 * least_k**2
        assert pi_low**2 * (((count + 1) / horizontal) ** 2 + m**2) > 4 * greatest_k**2
    assert pi_low * (len(wanted) + 1) > 2 * greatest_k
    return sum(wanted)


host_count = rows(Q(1), [6, 6, 5, 4, 2])
room_count = rows(cut, [6, 6, 5, 4, 1])
assert host_count - room_count == 1
inner_room_count = rows(Q(".944"), [6, 6, 5, 4, 1])
upper_guard_count = rows(Q(".957"), [6, 6, 5, 4, 1])
assert inner_room_count == upper_guard_count == 22
assert pi_low**2 / ((1 - cut) ** 2 * (horizontal**2 + 1)) - 1 / (4 * cut**2) > k_high**2
diagonal_floor = Q("1.60")
assert (alpha_floor * (1 + horizontal)) ** 2 > 2 * diagonal_floor**2
distance = Q(".2")
assert 2 * (diagonal_floor - distance) ** 2 > (horizontal + distance) ** 2 + (1 + distance) ** 2
print("Strict host, room, collar counts:", host_count, room_count, 0)
print("Finite material band, inner and outer counts:", inner_room_count, upper_guard_count)
print("Verified Hausdorff separation from every filled ellipse > 0.20.")
