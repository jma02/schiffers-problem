"""Check the translated spline and its two-mode spectral enclosure."""

import sys
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
roof = import_module("265-shifted-roof")


def check():
    roof.guard.configure()
    cuts = roof.shifted_cuts()
    left, right = cuts[0], cuts[-1]
    assert (left, right) == (F(-37635, 8192), F(47759, 8192))
    rows = [(-1, 0, -left), (1, 0, right)]
    nodes = sorted(set(cuts) | {F(j, 8) for j in range(-38, 50) if left < F(j, 8) < right})
    for x in nodes:
        y, slope, _ = roof.graph(x)
        rows.append((-slope, F(1), y - x * slope))
    for a, b, c in rows:
        assert c > 0 and c**2 > roof.RADIUS**2 * (a**2 + b**2)
    for l, r in pairwise(cuts):
        mid = (l + r) / 2
        y, slope, second = roof.graph(mid)
        assert second <= 0 and min(roof.graph(x)[0] for x in (l, r)) > 0
        for t in (l - mid, r - mid):
            assert roof.graph(mid + t)[:2] == (y + slope*t + second*t**2/2, slope + second*t)
    counts, cells = roof.guard.roof.poly.spectrum.count(rows, F(1, 32))
    print(f"Bounds by parity: {counts} on {cells} upper cells.", flush=True)
    assert counts == [2, 0]


if __name__ == "__main__":
    check()
