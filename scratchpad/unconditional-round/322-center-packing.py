"""Certify the pair separations used in the three-candidate radius-3.45 bound."""

from collections import Counter
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
spectral = import_module("322-equal-disks")

RADIUS = F(69, 20)
MIN_DISTANCE = F(23, 5)
MAX_DISTANCE = F(13, 2)


def check_range(left, right, step, mesh, counts):
    while left < right:
        end = min(left + step, right)
        pair = spectral.centerline_counts(RADIUS, left, end, mesh)
        assert sum(pair) <= 2, (left, end, pair)
        counts[pair] += 1
        left = end


if __name__ == "__main__":
    # For 0<x<=RADIUS the alternating series of 2J_1(x)/x is bounded
    # below by this cubic in y=x²/4 (the omitted terms decrease).
    # Its derivative is -((y-4)^2+8)/48, so the endpoint suffices.
    y = (RADIUS / 2)**2
    assert 1-y/2+y*y/12-y**3/144 > 0
    assert MAX_DISTANCE**2 < 2 * MIN_DISTANCE**2

    counts = Counter()
    check_range(F(0), F(9, 2), F(1, 4), F(1, 6), counts)
    check_range(F(9, 2), MIN_DISTANCE, F(1, 10), F(1, 8), counts)
    check_range(MAX_DISTANCE, 2 * RADIUS, F(1, 10), F(1, 8), counts)
    assert sum(counts.values()) == 23
    print(f"Certified {sum(counts.values())} intervals, even/odd upper counts {dict(counts)}.")
    print("Every pair of distinct candidates of radius <= 3.45 has 4.60 < d < 6.50.")
