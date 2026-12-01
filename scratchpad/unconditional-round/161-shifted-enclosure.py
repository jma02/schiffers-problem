"""Certify the planar soft-obstacle kR < 1 bound with rational intervals.

Run from the repository root with
    python3 -I scratchpad/unconditional-round/161-shifted-enclosure.py
"""

from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from disk_equator import I, PI, usqrt  # noqa: E402
from disk_exterior import K, hankel_box  # noqa: E402
from quantitative_m2_cert import (  # noqa: E402
    enclose_bound,
    upward_decimal,
    verify_constants,
    verify_spectral_radius,
)


SHIFT = F(3, 2)
RADIUS = F(19, 5)
ANCHOR = RADIUS - SHIFT
FAR = RADIUS + SHIFT
LAMBDA = F(7, 4)
BINS = 8


def coefficients():
    """Bound the constant and the quadratic of the two retained modes."""
    jx, yx = hankel_box(F(1), F(1))
    js, ys = hankel_box(ANCHOR, ANCHOR)
    # The archived formula (7) bounds sum_{|n|>K} q_n |H_n(ANCHOR)|^j.
    tail0, tail1, tail2 = enclose_bound(F(1), LAMBDA, ANCHOR)["tails"]
    total0 = tail0
    total2 = ANCHOR * tail2
    remainder1 = usqrt(ANCHOR) * tail1
    q = []
    c2 = []
    for n in range(K + 1):
        denominator = LAMBDA * jx[n] - yx[n]
        assert jx[n].lo > 0 and denominator.lo > 0
        q.append(jx[n] / denominator)
        c2.append(I(2) / I(*PI) if n == 0 else ANCHOR * (js[n].sq() + ys[n].sq()))
        weight = 1 if n == 0 else 2
        total0 += weight * q[n].hi
        total2 += weight * (q[n] * c2[n]).hi
        if n >= 2:
            remainder1 += weight * q[n].hi * usqrt(c2[n].hi)

    constant = usqrt(total0 * total2) + remainder1
    polynomial = (q[0].sq() * c2[0], 8 * q[0] * q[1] / I(*PI), 4 * q[1].sq() * c2[1])
    return constant, polynomial


def evaluate_bin(lo, max_cosine, constant, polynomial):
    b0, b1, b2 = polynomial
    # Convexity in the actual cosine reduces the interval to its two ends.
    def endpoint(t):
        return (b0 + b1 * t + b2 * t**2).hi

    peak = max(endpoint(F(-1)), endpoint(max_cosine))
    squared = (1 + LAMBDA**2) * (constant + usqrt(peak)) ** 2 / (4 * lo)
    return usqrt(squared)


def certify():
    verify_constants()
    verify_spectral_radius(RADIUS)
    constant, polynomial = coefficients()
    print('upper bound for A:', upward_decimal(constant, 8))
    upper_bounds = []
    for j in range(BINS):
        lo = ANCHOR + (FAR - ANCHOR) * j / BINS
        hi = ANCHOR + (FAR - ANCHOR) * (j + 1) / BINS
        max_cosine = (hi**2 + SHIFT**2 - RADIUS**2) / (2 * SHIFT * hi)
        assert -1 <= max_cosine <= 1
        bound = evaluate_bin(lo, max_cosine, constant, polynomial)
        upper_bounds.append(bound)
        print(f'[{lo}, {hi}]  {upward_decimal(bound, 8)}')
    far_bound = evaluate_bin(FAR, F(1), constant, polynomial)
    upper_bounds.append(far_bound)
    print(f'[{FAR}, infinity)  {upward_decimal(far_bound, 8)}')
    assert max(upper_bounds) < F(983, 1000)
    print('Certified |scattered field| < 0.983 everywhere outside the shifted disk.')


if __name__ == '__main__':
    certify()
