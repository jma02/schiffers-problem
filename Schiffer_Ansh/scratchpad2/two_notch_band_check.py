"""Certify the two-notch frequency band. Requires numpy and python-flint."""

from fractions import Fraction
from math import ceil

from flint import ctx

from disk_frequency_atlas_check import certify_box, disk_data


def half_disk_count(endpoint):
    """Each positive angular order contributes a single sine mode."""
    hankel, _ = disk_data(endpoint)
    roots = 0
    count = 0
    for n in reversed(range(1, ceil(Fraction(endpoint)) + 1)):
        current = hankel[n].real
        following = hankel[n + 1].real
        assert current > 0 or current < 0
        assert following > 0 or following < 0
        if (current > 0) != (following > 0):
            roots += 1
        count += roots
    return count


def main():
    ctx.prec = 128
    left, right = "7.02", "7.588"
    assert half_disk_count(left) == half_disk_count(right) == 4
    pending = [(Fraction(left), Fraction(right))]
    leaves = 0
    while pending:
        a, b = pending.pop()
        if certify_box(a, b, 7):
            leaves += 1
            continue
        assert b - a > Fraction(1, 1_000_000)
        mid = (a + b) / 2
        pending.extend([(a, mid), (mid, b)])
    print(f"[{left}, {right}] four half-disk modes and seven "
          f"half-circle sign changes in {leaves} verified subintervals")


if __name__ == "__main__":
    main()
