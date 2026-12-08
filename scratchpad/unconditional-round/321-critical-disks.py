"""Bracket the first three-mode disk union and determine its threshold parity."""

from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
sweep = import_module("199-disk-union")
parity = import_module("205-symmetric-count")
fem = import_module("207-inner-modes")
bracket = import_module("221-two-disks")

SMALL = F(2367, 1000)
LARGE_LO = F(3807, 1000)
LARGE_HI = F(3815, 1000)


def upper_counts(left, right, h):
    data = sweep.union_moments(SMALL, LARGE_HI, left, right, h)
    half = {p: tuple(F(t, sweep.MOMENT_SCALE) for t in row)
            for p, row in data.items() if p[1] >= 0}
    even, seam = parity.upper_system(half, h, F(1))
    odd = [row.copy() for row in even]
    for idx, weight in seam:
        odd[idx][idx] += weight
    return tuple(parity.fitted.inertia_bound(mat, parity.SAFETY) for mat in (even, odd))


def two_even_trials(left, right, sectors=20, layers=18):
    # This smaller disk lies in every moving disk of the interval.
    mid = (left + right) / 2
    small = SMALL - (right - left) / 2
    center = (max(-LARGE_LO, mid - small) + min(LARGE_LO, mid + small)) / 2
    disks = [(-center, LARGE_LO), (mid - center, small)]
    assert all(abs(x) < r for x, r in disks)
    rays, reaches = [], []
    for i in range(4 * sectors):
        quadrant, j = divmod(i, sectors)
        x, y = sectors - j, j
        for _ in range(quadrant):
            x, y = -y, x
        rays.append((x, y))
        maxima = []
        for pos, radius in disks:
            lo, hi = 0, 16 * fem.TICKS
            while hi - lo > 1:
                z = (hi + lo) // 2
                if (F(x * z, fem.TICKS) - pos)**2 + F(y * z, fem.TICKS)**2 <= radius**2:
                    lo = z
                else:
                    hi = z
            maxima.append(lo)
        reaches.append(maxima)
    owners = [max(range(2), key=lambda c: min(reaches[i][c], reaches[(i+1) % len(rays)][c]))
              for i in range(len(rays))]
    rim = []
    for i, (x, y) in enumerate(rays):
        factor = min(reaches[i][owners[i-1]], reaches[i][owners[i]])
        rim.append((x * factor, y * factor))
    points, faces, free, denominator = fem.mesh_from_rim(rim, layers)
    # Restrict to the upper half and reflect each completed trial evenly.
    # The nodes on the diameter carry natural boundary conditions.
    ids = [i for i, (_, y) in enumerate(points) if y >= 0]
    index = {old: new for new, old in enumerate(ids)}
    half_faces = [tuple(index[i] for i in tri) for tri in faces if all(i in index for i in tri)]
    terms = list(fem.local_data([points[i] for i in ids], half_faces))
    values = fem.choose_trials(terms, sum(i < free for i in ids), denominator, 2)
    fem.verify(terms, values, 2, denominator, F(1))


def main():
    left = F(0)
    inactive = active = 0
    while left < SMALL + LARGE_HI:
        right = min(left + F(1, 4), SMALL + LARGE_HI)
        even, odd = upper_counts(left, right, F(1, 8))
        if (even, odd) == (2, 1):
            two_even_trials(left, right)
            active += 1
        else:
            assert even + odd <= 2, (left, right, even, odd)
            inactive += 1
        print(f"Separation [{left}, {right}], upper even/odd = {even}/{odd}", flush=True)
        left = right
    print(f"Covered {inactive + active} intervals; two strict even trials on {active}.")
    bracket.obstruction()


if __name__ == "__main__":
    main()
