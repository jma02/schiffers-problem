"""Certify one-wave identification using a measured outgoing norm or a few angular coefficients."""

from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
trace = import_module("162-trace")
GUARD = F(383, 100)


def envelope(a, slope, optical, order=16):
    """Three sums for the weighted coefficient ball, with both signs of each order."""
    ((_, weights),) = trace.weight_rows(a, [slope], order)
    hankel2 = trace.hankel2_upper(GUARD, order)
    tail = trace.tail_bounds(a, GUARD, order)
    q = [upper for _, upper in weights]
    z = sum(q) + tail[0, 0]
    h1 = sum(q[n] * trace.usqrt(hankel2[n]) for n in range(order + 1)) + tail[1, 0]
    h2 = sum(q[n] * hankel2[n] for n in range(order + 1)) + tail[2, 0]
    center = trace.usqrt(1 + optical**2) * h1 / 2
    return center, h2, (1 + optical**2) * z / 4


def weak_echo(a, s, slope, optical):
    center, h2, offset = envelope(a, slope, optical)
    assert slope >= optical
    return center + trace.usqrt(h2 * ((slope - optical) * s * s + offset))


if __name__ == "__main__":
    trace.verify_constants()
    for a, s, t, ell in [
        (F(11, 5), F(73, 100), F(22), F(1, 5)),
        (F(233, 100), F(67, 100), F(35), F(1, 5)),
        (F(12, 5), F(51, 100), F(315), F(1, 5)),
        (F(6012, 2500), F(19, 100), F(42600), F(0)),
    ]:
        upper = weak_echo(a, s, t, ell)
        assert upper < 1, (a, s, float(upper))
        print(
            f"kR <= {a}, S <= {s}, exterior scattered modulus < {float(upper):.8f} (rounded)."
        )

    # The imaginary part of the normalized forward value can tighten the same estimate.
    _, weighted_field, _ = envelope(F(233, 100), F(27), F(0))
    assert F(1411, 100) * weighted_field < 1
    print("At kR <= 2.33, -27 Re Z - Im Z <= 14.11 also gives a singleton.")
