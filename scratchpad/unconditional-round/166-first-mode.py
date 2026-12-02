"""Rational checks for the shape-uniform exterior estimate at kR = 5/2."""

import sys
from fractions import Fraction as F
from math import factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from disk_exterior import hankel_box
from quantitative_m2_cert import verify_constants, verify_spectral_radius


def certify():
    verify_constants()
    endpoint = F(33, 10)
    verify_spectral_radius(endpoint)
    j, _ = hankel_box(endpoint, endpoint)
    # t J1'(t) + 30 J1(t) = t J0(t) + 29 J1(t).
    assert (j[0] * endpoint + j[1] * 29).lo > 0
    j, y = hankel_box(F(3), F(3))
    mag = [j[i] * j[i] + y[i] * y[i] for i in range(2)]
    assert mag[0].lo > 0 and max(v.hi for v in mag) < 1
    assert 9 * mag[1].hi < 16 * mag[0].lo

    cutoff = 128
    ratio = F(25, 36)
    weighted_sum = ratio ** (cutoff + 1) * (
        (cutoff + 2) / (1 - ratio) + ratio / (1 - ratio) ** 2
    )
    assert 2 * 17**2 * weighted_sum < F(1, 10**12)
    # Divide the contradiction estimate by X^2, assuming X >= scale * M^2 * P.
    # Here M = cutoff!, so 1/M <= 1 for the harmless lower-order terms.
    margin = 1 - F(34, cutoff + 2) - F(35 * 211, 10**6)
    scaled_rhs = F(68 + 212, 10**12) + F(211 * (cutoff + 34) * 3, 2 * 10**6)
    assert margin > scaled_rhs
    assert 80 * (11 * 10**12 + 2) < 10**15
    radius = 10**30 * factorial(cutoff) ** 4
    print("kR <= 5/2: explicit exterior trace and rival enclosure certified.")
    print(
        f"The conservative dimensionless enclosure radius has {len(str(radius))} digits."
    )


if __name__ == "__main__":
    certify()
