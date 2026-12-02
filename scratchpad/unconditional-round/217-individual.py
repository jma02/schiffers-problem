"""Two separate finite columns satisfy all native phase, optical and individual wall tests."""

import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
joint = import_module("217-axial-pair")
w = joint.w
Cx, Iv, const = joint.Cx, joint.Iv, joint.const
# Real and imaginary numerators for b_2,...,b_10, with common denominator 2^43.
COLUMNS = {
    -1: [
        (2850514315926, -2313457420242),
        (-2688314350577, 2986832862483),
        (-1984544519496, 659595196497),
        (233842803165, -84050545557),
        (8343950548, -9444991895),
        (2156851147, -470686681),
        (-618855242, 269570063),
        (40613312, -15199317),
        (-4046338, 1804255),
    ],
    1: [
        (2144686775765, 1500400221675),
        (-4213761838146, 73625350370),
        (-1364785028002, -745656770488),
        (707661109633, -48831583719),
        (107791945738, 2758874013),
        (7656525664, 318530724),
        (300654813, -1356192),
        (38893626, 121866),
        (-160039, -116456),
    ],
}


def check(side):
    h = F(17, 4) if side < 0 else F(45, 8)
    rho = F(1, 16)
    rows = w.trace.bessel_rows(F(227, 100), 10)
    ratio = [
        Iv(const(y[0]).lo, const(y[1]).hi) / Iv(const(j[0]).lo, const(j[1]).hi)
        for j, y in rows
    ]
    H = joint.extended.extended_hankel(np.array([float(h)]), 12)

    def harmonic(m):
        return H[abs(m)][0] * ((-1 if m < 0 and m % 2 else 1) * (side if m % 2 else 1))

    readings, normals = [], []
    for n in range(11):
        weight = 1 if n == 0 else 2
        second = -(harmonic(n - 2) + 2 * harmonic(n) + harmonic(n + 2)) * 0.25
        normal = (harmonic(n - 1) - harmonic(n + 1)) * (side * 0.5)
        normals.append(normal * weight)
        readings.append(
            (
                harmonic(n) * weight,
                (second * float(1 - rho) - normal * float(rho)) * weight,
            )
        )
    sn, cs = w.wall.trig(const(side * h))
    plane = Cx(cs, sn)
    A, B = readings[0]
    C, D = readings[1]
    det = A * D - B * C
    assert det.abslo() > 0

    def evaluate(t):
        fixed = [Cx(const(F(x, 2**43)), const(F(y, 2**43))) for x, y in COLUMNS[side]]
        fixed[0] = fixed[0] + t
        # Solve both complex contact equations exactly on the whole t-interval.
        r = -plane
        s = plane.timesi() * float(rho) * side
        for (c, d), b in zip(readings[2:], fixed):
            r = r - c * b
            s = s - d * b
        values = [(r * D - s * C) / det, (A * s - B * r) / det, *fixed]
        optical = Iv(0)
        energy = Iv(0)
        moment = Cx(Iv(0))
        for n, (b, sn) in enumerate(zip(values, ratio)):
            weight = 1 if n == 0 else 2
            prod = b.timesi(-n)
            optical = optical + (b.abs2() + prod.re) * weight
            energy = energy + (-sn * b.abs2() + prod.im) * weight
            moment = moment + (b * b * Cx(sn, Iv(-1)) - b.timesi(n + 1)) * weight
        normal = plane.timesi() * side
        for derivative, b in zip(normals, values):
            normal = normal + derivative * b
        return optical, energy + Iv(moment.absup()), normal.abslo()

    dt = 2.0**-20
    left = evaluate(Iv(-dt))[0]
    right = evaluate(Iv(dt))[0]
    _, phase, normal = evaluate(Iv(-dt, dt))
    assert left.hi < 0 < right.lo or right.hi < 0 < left.lo
    assert phase.hi < 0 and normal > 0
    print(
        f"x={float(side * h):g}, optical endpoints [{left.lo:.7g},{left.hi:.7g}] / [{right.lo:.7g},{right.hi:.7g}], Q+|C| upper {phase.hi:.7g}, normal modulus lower {normal:.7g}."
    )


if __name__ == "__main__":
    w.wall.verify_constants()
    assert F(17, 4) + F(45, 8) > joint.WIDTH
    for side in (-1, 1):
        check(side)
