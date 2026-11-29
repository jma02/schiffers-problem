"""Dirichlet dipole test on the chamber common to native obstacle rotations.

Supply geometry JSON records written by counterexample_product_gap_control.py.
The proof checks a full covered circle by interval arithmetic. Each angular
cell gets its own witness sector and rotation. Incidence does not enter.
"""

import argparse
import json
from fractions import Fraction
from math import factorial
from pathlib import Path

from mpmath import iv


def bessel_sign(order, x):
    """Exact sign enclosure from consecutive alternating series partial sums."""
    z = Fraction(x) / 2
    term = acc = z**order / factorial(order)
    for m in range(1, 32):
        term *= -z * z / (m * (m + order))
        old = acc
        acc += term
    assert abs(term * z * z / (32 * (32 + order))) < abs(term)
    return (min(old, acc), max(old, acc))


def frequency_gap():
    # The first Dirichlet dipole frequency on the oval is bounded above by
    # disk comparison. For avoiding k we only need the second dipole frequency
    # of the enclosing disk strictly larger.
    r = Fraction(".99998")
    p = r * r
    assert Fraction("1.2") * p**5 + 10000 * (p - 1) < 1
    assert bessel_sign(1, "3.832")[1] < 0
    assert bessel_sign(1, "7.014")[1] < 0
    assert Fraction("7.014") / Fraction("1.830") > Fraction("3.832") / r
    # For the C5 band comparison, angular monotonicity reduces all other
    # orders to |m|=4. Its first zero exceeds sqrt(pi^2+15.75)>5.
    # Hence its second exceeds 5+pi, so positivity at 7.2 puts the first
    # above 7.2. The third J1 root exceeds 3*pi by the same spacing.
    assert bessel_sign(4, "7.2")[0] > 0
    assert Fraction("7.2") > Fraction("1.86") * Fraction("3.832") / r
    # sqrt(x)J1(x) satisfies -v''+3/(4x²)v=v. Consecutive zeros,
    # including zero itself, are separated by more than pi. These two
    # negative signs bracket the first zero from above and second from below.


def certify(path, cells, ring):
    rec = json.loads(path.read_text(), parse_float=str)
    iv.dps = 25
    num = iv.mpf
    degree = rec["degree"]
    x = list(map(num, rec["x"]))
    assert len(x) == 2 * degree + 5
    inner = num(rec["inner"])
    cap = num("1.858")
    a = inner + num(".0005")
    assert a < inner + num(".8") * (cap - inner)
    radius = num(ring)
    assert Fraction(ring) <= Fraction("1.830") and radius < cap
    cut = 1 - (a - inner) / (num(".9") * (cap - inner))
    center = (21 + inner) / 2
    width = (21 - inner) / 2
    # In the whole old radial range [a,cap] the superellipse admits at
    # least this angular fraction. The aperture turn is identically zero.
    y = (1 - ((center - a) / width) ** 80) ** (num(1) / 80)
    nose = x[-2]
    min_nose = min(num(0), nose.a)
    deg = iv.pi / 180
    windows = [
        (c * deg, (h * deg - num(".44") + min_nose) * y)
        for c, h in ((40, 40), (220, 140))
    ]
    up = num(".071")
    lo = num("-.36")
    # Saturated radial shift as logistic rational, monotone in S
    # and zero when S=0. This avoids using interval inverse hyperbolics.
    tally = [0] * 10
    highest = -10.0
    for cell in range(cells):
        theta = num([cell, cell + 1]) * 36 * deg / cells
        chosen = None
        for j in range(10):
            t = theta + j * 36 * deg
            if not any(
                abs(t - ax + q * 2 * iv.pi) < half
                for ax, half in windows
                for q in (-1, 0, 1)
            ):
                continue
            S = x[0] + sum(
                x[m] * iv.cos(m * t) + x[degree + m] * iv.sin(m * t)
                for m in range(1, degree + 1)
            )
            E = iv.exp(4 * S.b / (up - lo))
            d = up * (-lo) * (E - 1) / (up - lo * E)
            edge = a + cut * d
            if edge < radius and (chosen is None or float(edge.b) < chosen[0]):
                chosen = float(edge.b), j
        if chosen is None:
            raise AssertionError(f"Uncovered angular cell {cell}/{cells}")
        highest = max(highest, chosen[0])
        tally[chosen[1]] += 1
    print(
        path.name,
        "covered circle",
        ring,
        "angular cells",
        cells,
        "largest verified lower-face upper bound",
        f"{highest:.9f}",
        "witness rotation counts",
        tally,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("records", nargs="+", type=Path)
    ap.add_argument("--cells", type=int, default=240)
    ap.add_argument("--radius", default="1.830")
    args = ap.parse_args()
    frequency_gap()
    for record in args.records:
        certify(record, args.cells, args.radius)
