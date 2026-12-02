"""Rational arithmetic for the uniform current-area and list constants."""

from fractions import Fraction as F
from math import ceil
import sys


def verify_constants():
    # m=64 ceil((64 A)^2), A>=1. Then sqrt(m)>=512 and
    # sqrt(2m+1)+3 <= (17/12 + 3/512)sqrt(m) <= (10/7)sqrt(m).
    smallest = 64**3
    assert F(17, 12)**2 >= 2 + F(1, smallest)
    assert F(17, 12) + F(3, 512) < F(10, 7)
    m = smallest + 64
    q = 2*(m+1) + 1
    guard = 64*(m+1)**2
    area = 4*q*q + 36*F(22, 7)*F(200, 49)*m*(guard+1)
    # Use pi>3 and j01>2.4 for the planar two-nodal-domain area cost.
    assert area < 54 * 10**19
    assert area / (2*3*F(12, 5)**2) < 16 * 10**18


def area_bound(a):
    a = max(F(1), a)
    m = 64*ceil((64*a)**2)
    q = 2*(m+1) + 1
    guard = 64*(m+1)**2
    return 4*q*q + 36*F(22, 7)*F(200, 49)*m*(guard+1)


if __name__ == "__main__":
    verify_constants()
    radius = F(sys.argv[1]) if len(sys.argv)>1 else F(1)
    bound = area_bound(radius)
    assert bound < 54 * 10**19 * max(1, radius)**6
    print(f"For kR <= {radius}, scaled hidden area < {ceil(bound):,}.")
    print(f"log2(list length) < {ceil(bound / (2*3*F(12, 5)**2)):,}.")
