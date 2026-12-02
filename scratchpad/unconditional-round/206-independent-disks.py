"""Verify one-wave injectivity for independently centered disks of radius 3.34."""

from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
disks = import_module("199-disk-union")
reflection = import_module("205-symmetric-count")
RADIUS = F(167, 50)


def refined_count(left, right, h, small=RADIUS, large=RADIUS):
    moments = disks.union_moments(small, large, left, right, h)
    upper = {p: tuple(F(t, disks.MOMENT_SCALE) for t in values)
             for p, values in moments.items() if p[1] >= 0}
    even, seam = reflection.upper_system(upper, h, F(1))
    odd = [row.copy() for row in even]
    for i, weight in seam:
        odd[i][i] += weight
    counts = [reflection.fitted.inertia_bound(mat, reflection.SAFETY) for mat in (even, odd)]
    print(f"{left} <= separation <= {right}, h={h}, "
          f"{len(upper)} upper cells, even/odd counts {counts}", flush=True)
    return sum(counts)


def certify():
    left = F(0)
    while left < 2 * RADIUS:
        right = min(left + F(1, 8), 2 * RADIUS)
        if F(41, 8) <= left < 6:
            # Four smaller intervals cover this entire coarse interval.
            for j in range(4):
                lo = left + F(j, 32)
                hi = lo + F(1, 32)
                if F(173, 32) <= lo < F(181, 32):
                    middle = (lo + hi) / 2
                    assert refined_count(lo, middle, F(1, 32)) <= 2
                    assert refined_count(middle, hi, F(1, 32)) <= 2
                else:
                    assert refined_count(lo, hi, F(1, 20)) <= 2
        else:
            assert disks.count_interval(RADIUS, RADIUS, left, right, F(1, 8)) <= 2
        left = right
    print(f"All center separations excluded through independent radius {RADIUS}.")


if __name__ == "__main__":
    certify()
