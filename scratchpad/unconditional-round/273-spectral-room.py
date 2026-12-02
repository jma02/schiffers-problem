"""Count modes for two compensated changes to the 2.26 comparison curve."""

import sys
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
base = import_module("265-shifted-roof")


def bump(x, center, spacing):
    t = abs((x - center) / spacing)
    side = 1 if x >= center else -1
    if t <= F(1, 2):
        return 1 - F(4, 3)*t**2, -F(8, 3)*side*t/spacing, -F(8, 3)/spacing**2
    if t <= F(3, 2):
        v = F(3, 2) - t
        return F(2, 3)*v**2, -F(4, 3)*side*v/spacing, F(4, 3)/spacing**2
    return 0, 0, 0


def check(amplitude):
    base.guard.configure()
    cuts = base.shifted_cuts()
    left, right = cuts[0], cuts[-1]
    bumps = ((F(2), F(1), amplitude), (F(-3, 8), F(5, 4), -amplitude))
    onset = F(7, 2)
    nodes = {onset, *cuts}
    for center, h, _ in bumps:
        nodes.update(center + j*h/2 for j in (-3, -1, 1, 3))
    nodes.update(F(j, 8) for j in range(-38, 50) if left < F(j, 8) < right)
    nodes = sorted(nodes)

    def graph(x):
        y, slope, second = base.graph(x)
        for c, h, weight in bumps:
            v, d, dd = bump(x, c, h)
            y += weight * v
            slope += weight * d
            second += weight * dd
        u = max(F(0), x - onset)
        return y + u**2/128, slope + u/64, second + F(x > onset, 64)

    for l, r in pairwise(nodes):
        mid = (l+r)/2
        y, slope, second = graph(mid)
        assert second <= 0 and min(graph(x)[0] for x in (l, r)) > 0
        for dx in (l-mid, r-mid):
            assert graph(mid+dx)[:2] == (y + slope*dx + second*dx**2/2, slope + second*dx)
    rows = [(-1, 0, -left), (1, 0, right)]
    for x in nodes:
        y, slope, _ = graph(x)
        rows.append((-slope, 1, y-x*slope))
    assert all(c > 0 and c**2 > F(227, 100)**2 * (a**2+b**2) for a, b, c in rows)
    counts, cells = base.guard.roof.poly.spectrum.count(rows, F(1, 32))
    print(f"Amplitude {amplitude}: parity bounds {counts} on {cells} upper cells.", flush=True)
    assert counts == [2, 0]


if __name__ == "__main__":
    for amplitude in (F(1, 64), F(1, 32)):
        check(amplitude)
