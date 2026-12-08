"""Transfer the 332 singleton certificate using its original numerical enclosures."""

from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
native = import_module("330-native-progress")
forward = import_module("328-weighted-forward")
trace = forward.moment.w.trace
base = F(2301, 1000)
endpoint = base + F(1, 10**19)
order = 24


def seed(a):
    previous = trace.ratio_previous(order, a)
    inverse = 1 / (2 * order / a - previous)
    first = order + 1
    pivot = 2 * first - a * previous - 2 * a * a / (4 * (first + 1) - a * a)
    hankel = trace.abs2_bounds(trace.bessel_rows(a, order)[order])[0]
    assert 0 < inverse < 1 and pivot > 0 and hankel > 0
    return inverse, pivot, hankel


def tail_comparison():
    # Every spatial tail anchor is in (1/64) Z. Large radii need no enumeration.
    v0, p0, h0 = seed(base)
    v1, p1, h1 = seed(endpoint)
    c = lambda r: 2 * order / r + trace.ratio_previous(order, r)
    assert F(147, 64) < base < endpoint < F(148, 64)
    assert c(F(148, 64)) * v0 >= 1  # This anchor cannot pass the original test.
    ceiling = max(c(F(i, 64)) for i in range(149, 161))
    # For r >= 5/2, the previous-order ratio is at most one.
    assert ceiling >= 2 * order / F(5, 2) + 1 and ceiling >= 1
    q = (v1 / v0) ** 2
    z0, z1 = (ceiling * v0) ** 2, (ceiling * v1) ** 2
    assert 1 <= q and 0 < z0 <= z1 < 1
    amplification = p0 * h0 / (p1 * h1) * q**4 * ((1 - z0) / (1 - z1))**5
    assert amplification < 1 + F(353, 10**19) < 1 + F(1, 2**54)
    return amplification


def finite_inputs():
    old = trace.bessel_rows(base, forward.N + 1)
    new = trace.bessel_rows(endpoint, forward.N + 1)
    for pair, other in zip(old, new, strict=True):
        for band, later in zip(pair, other, strict=True):
            assert tuple(map(float, band)) == tuple(map(float, later))
    assert all(j[0] > 0 for j, _ in new)
    assert new[order][1][1] < new[order-1][1][0] < 0 and 2 * order / endpoint > 2


def weighted_inputs():
    assert forward.a == base and native.radius == base
    original, old_hankel = forward.rim()
    with patch.object(forward, "a", endpoint):
        forward.rim.cache_clear()
        changed, new_hankel = forward.rim()
        for x, y in ((original, changed), (old_hankel.re, new_hankel.re),
                     (old_hankel.im, new_hankel.im)):
            assert np.array_equal(x.lo, y.lo) and np.array_equal(x.hi, y.hi)
        forward.certify_coercivity(changed)
        assert forward.tail() == F(1, 10**8)
    forward.rim.cache_clear()


def geometry():
    assert endpoint < native.old.TARGET
    bank = native.base.wall.manifest()
    exempt = {piece[0] for piece in native.base.inherited_pieces(bank)}
    assert exempt == {46, 47, 48}
    rows = [r for r in native.base.wall.energy.energy_rows() if r[0] not in exempt]
    assert not native.base.wall.energy.failing_rows(endpoint, rows)
    with patch.object(native.base.wall.wall.curve, "RADIUS", endpoint):
        native.base.wall.wall.curve.facets()
    assert all(h > 0 and h*h > endpoint**2 * (u*u + v*v)
               for u, v, h in native.base.envelope.physical.wider_rows())


if __name__ == "__main__":
    geometry()
    finite_inputs()
    tail_comparison()
    weighted_inputs()
    print("All retained radial intervals and the weighted rim matrix transfer.")
    print("Every admissible order-24 tail fits its original outward endpoint.")
    print(f"Singleton endpoint {endpoint}.")
