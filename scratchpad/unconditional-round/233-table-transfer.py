"""Transfer the 2.22 proof to a strictly larger rational reporting radius."""

import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
previous = import_module("223-curved-refinement")
BASE = F(111, 50)
RADIUS = BASE + F(1, 10**20)


def check_mode(w):
    n = w.wall.ORDER
    base = w.trace.bessel_rows(BASE, n)
    later = w.trace.bessel_rows(RADIUS, n)
    for rows in (base, later):
        assert all(j[0] > 0 for j, _ in rows)
        assert rows[-1][1][1] < rows[-2][1][0] < 0
    assert 2 * n / RADIUS > 2
    for before, after in zip(base, later, strict=True):
        for interval, other in zip(before, after, strict=True):
            assert tuple(map(float, interval)) == tuple(map(float, other))

    # The 204 adaptive suggestions use the midpoint ratio directly.
    def suggested_ratio(rows):
        j, y = rows[0]
        return float(sum(y) / sum(j))

    assert suggested_ratio(base) == suggested_ratio(later)
    if n == 16:
        weights = [w.trace.weight_rows(a, w.jets.LAM, n) for a in (BASE, RADIUS)]
        for (lam, weights0), (other, weights1) in zip(*weights, strict=True):
            assert lam == other
            for x, y in zip(weights0, weights1, strict=True):
                assert tuple(map(float, x)) == tuple(map(float, y))
    anchors = {F(i, 8) for i in range(20, 33)} | set(map(F, (5, 6, 8, 12, 16)))
    if n == 24:
        anchors |= {F(i, 64) for i in range(208, 241)}
    for r in sorted(anchors):
        t0, t1 = (w.jets.tail_table(a, r) for a in (BASE, RADIUS))
        assert t0.keys() == t1.keys()
        for key in t0:
            assert np.array_equal(t0[key].lo, t1[key].lo)
            assert np.array_equal(t0[key].hi, t1[key].hi)
    # The ordinary real energy also uses a two-sided constant for this entry.
    z0, z1 = (w.trace.tail_bounds(a, F(5, 2), n)[0, 0] for a in (BASE, RADIUS))
    assert float(z0) == float(z1)
    print(
        f"Order {n}: all Bessel endpoints, trace inputs and {len(anchors)} tail tables agree."
    )


def verify():
    assert previous.RADIUS == BASE < RADIUS < F(227, 100)
    previous.configure()
    check_mode(previous.old.ORDINARY)
    check_mode(previous.jet.w)
    print(f"All 2,084,934 verified 2.22 box checks apply at {RADIUS}.")


if __name__ == "__main__":
    verify()
