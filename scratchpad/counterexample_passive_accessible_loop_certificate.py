"""Rational geometric bounds for the first ordinary satellite's characteristic loop."""

import json
from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path

from counterexample_peripheral_dipole_certificate import J, j1_sign

HERE = Path(__file__).parent
K = Q("12.092744389588")
STRIP = Q(".0035")
CENTER = (Q(".001686"), -Q(".002685"))
RADIUS = Q(".0002")


def read(name):
    return json.loads((HERE / name).read_text(), parse_float=Decimal)


def profile_bounds(profile):
    values = list(map(Q, profile))
    d = (len(values) - 1) // 2
    cosine, sine = values[1 : d + 1], values[d + 1 :]
    norms = [
        (
            (abs(values[0]) if p == 0 else 0)
            + sum(
                m**p * (abs(c) + abs(s))
                for m, (c, s) in enumerate(zip(cosine, sine), 1)
            )
        )
        / K
        for p in range(3)
    ]
    value = (values[0] + sum(cosine)) / K
    slope = sum(m * s for m, s in enumerate(sine, 1)) / K
    return d, value, slope, norms


def exp_major(x, terms=80):
    total = term = Q(1)
    for i in range(1, terms):
        term *= x / i
        total += term
    return total + term * x / terms / (1 - x / (terms + 1))


def main():
    rec = read("counterexample_passive_band18_explicit.json")
    owner = read(rec["owner"])[0]
    base = profile_bounds(owner["wall"])
    correction = profile_bounds(rec["wall_correction"])
    assert (base[0], correction[0]) == (18, 3072)
    assert max(map(Q, rec["results"][0]["beta"])) < Q("1e-8")
    assert j1_sign(J - Q("1e-18"))[0] > 0 and j1_sign(J + Q("1e-18"))[1] < 0
    jerr = Q("1e-18") / K
    a = J / K + base[1] + correction[1]
    b = base[2] + correction[2]
    assert Q(".31649") < a - jerr < a + jerr < Q(".31651")
    assert abs(b) < Q(".00021")
    assert (
        exp_major(18 * STRIP) < 2
        and exp_major(3072 * STRIP) < 50000
        and exp_major(STRIP) < Q("1.01")
    )
    stripnorm = [2 * x + 50000 * y for x, y in zip(base[3], correction[3])]
    assert stripnorm[1] < Q(".0013")
    zsecond = Q("1.01") * (
        (J / K + jerr) + stripnorm[0] + 2 * stripnorm[1] + stripnorm[2]
    )
    assert zsecond < Q(".35")
    realwiggle = base[3][0] + correction[3][0]
    assert (J / K - jerr - realwiggle - Q("1e-5")) * K > Q("3.82")
    assert (J / K + jerr + realwiggle + Q("1e-5")) * K < Q("3.85")
    positions = [tuple(map(Q, p)) for p in rec["positions"]]
    yx, yy = positions[0]
    assert all(x * x + y * y > Q(".3172") ** 2 for x, y in positions)
    assert all(
        (x - yx) ** 2 + (y - yy) ** 2 > Q(".0014") ** 2 for x, y in positions[1:]
    )
    assert (a - yx) ** 2 + yy * yy < Q(".00101") ** 2
    cr, ci = CENTER
    sr = a + b * cr - a * ci - yx
    si = b * ci + a * cr - yy
    assert abs(sr) + abs(si) + 2 * jerr < Q("1e-6")
    assert cr * cr + ci * ci < Q(".0032") ** 2 and ci + RADIUS < 0
    assert (a - jerr) * RADIUS - Q("1e-6") - zsecond * Q(".0034") ** 2 / 2 > Q(
        ".000060"
    )
    print("Physical central radius at zero", float(a), "slope", float(b))
    print("Upper bound on second derivative of Z in the strip", float(zsecond))
    print("Lower distance of the loop and stem from the first center exceeds 0.000060")
    print(
        "Support disks of radius 0.000010 and an independent strip displacement 0.000010 are admitted"
    )


if __name__ == "__main__":
    main()
