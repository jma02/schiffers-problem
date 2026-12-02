"""Exact forward flat-contact obstructions to the 264 comparison at two radii."""

import json
import sys
from fractions import Fraction as F
from importlib import import_module
from math import comb
from pathlib import Path

import numpy as np

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
old = import_module("264-contact-columns")
w, Cx, Iv, const = old.w, old.Cx, old.Iv, old.const


def bounds(q):
    return Iv(const(q[0]).lo, const(q[1]).hi)


def check(row):
    a, gap = F(row["a"]), F(row["gap"])
    x = old.CAP + gap
    assert F.from_float(float(x)) == x
    assert all(u * x < c for u, v, c in import_module("255-axial-caps").initial())
    coefficients = [Cx(const(F(u, 2**75)), const(F(v, 2**75))) for u, v in row["free"]]
    N = len(coefficients) + 1
    s = [bounds(y) / bounds(j) for j, y in w.trace.bessel_rows(a, N)]
    H = [z[0] for z in old.joint.extended.extended_hankel(np.array([float(x)]), N + 4)]
    hp = [-H[1]] + [(H[n - 1] - H[n + 1]) * 0.5 for n in range(1, N + 1)]
    weights = [1] + [2] * N
    p = [v * H[n] for n, v in enumerate(weights)]
    q = [v * (hp[n] / const(x) - H[n] * const(F(n)**2 / x**2)) for n, v in enumerate(weights)]

    def hankel(k):
        return H[k] if k >= 0 else (-1)**(-k) * H[-k]

    fourth = [
        sum((comb(4, k) * hankel(n - 4 + 2*k) for k in range(5)), Cx(Iv(0)))
        * const(F(wt, 16))
        for n, wt in enumerate(weights)
    ]
    det = p[0] * q[1] - p[1] * q[0]
    assert det.abslo() > 0
    sn, cs = w.wall.trig(const(x))
    plane = Cx(cs, sn)
    zero = Cx(Iv(0))

    def energies(t):
        b = [coefficients[0] + t, *coefficients[1:]]
        u = -plane - sum((y * z for y, z in zip(p[2:], b)), zero)
        v = -sum((y * z for y, z in zip(q[2:], b)), zero)
        b = [(u * q[1] - v * p[1]) / det, (v * p[0] - u * q[0]) / det, *b]
        optical, scalar, harmonic = Iv(0), Iv(0), zero
        for n, (z, wt) in enumerate(zip(b, weights)):
            drive = z.timesi(-n)
            optical += wt * (z.abs2() + drive.re)
            scalar += wt * (-s[n] * z.abs2() + drive.im)
            harmonic += wt * (z * z * Cx(s[n], Iv(-1)) - z.timesi(n + 1))
        ux = plane.timesi() + sum((wt * h * z for wt, h, z in zip(weights, hp, b)), zero)
        yyyy = sum((h * z for h, z in zip(fourth, b)), zero)
        residual = ux.re * yyyy.im - ux.im * yyyy.re
        return optical, scalar + Iv(harmonic.absup()), ux.abslo(), residual

    epsilon = 2**-29
    l, r = (energies(Iv(t))[0] for t in (-epsilon, epsilon))
    _, phase, norm_x, residual = energies(Iv(-epsilon, epsilon))
    assert l.hi < 0 < r.lo or r.hi < 0 < l.lo
    assert phase.hi < 0 and norm_x > 0
    assert residual.lo > 0 or residual.hi < 0
    print(f"At {a}, offset {gap}, Q+|C| <= {phase.hi:.9g}, |Ux| >= {norm_x:.7g}, fourth residual [{residual.lo:.7g}, {residual.hi:.7g}].")


if __name__ == "__main__":
    w.wall.verify_constants()
    rows = json.loads(Path(__file__).with_suffix(".json").read_text())
    assert [(F(r["a"]), F(r["gap"])) for r in rows] == [
        (F(57, 25), F(1, 8)), (F(57, 25), F(23, 128)),
        (F(229, 100), F(1, 8)), (F(229, 100), F(35, 128)),
    ]
    for row in rows:
        check(row)
