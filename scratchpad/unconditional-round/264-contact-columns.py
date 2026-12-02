"""Verify finite physical-coefficient relaxations at two forward flat jets."""

import json
import sys
from fractions import Fraction as F
from importlib import import_module
from math import comb
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
joint = import_module("217-axial-pair")
w, Cx, Iv, const = joint.w, joint.Cx, joint.Iv, joint.const
CAP = F(46735, 8192)


def verify(data):
    a = F(data["a"])
    offset = F(data["offset"])
    x = CAP + offset
    assert a == F(227, 100) and x == F.from_float(float(x))
    assert all(u * x < c for u, v, c in import_module("255-axial-caps").initial())
    free = data["free"]
    nmax = 1 + len(free)

    def interval(bounds):
        return Iv(const(bounds[0]).lo, const(bounds[1]).hi)

    s = [interval(y) / interval(j) for j, y in w.trace.bessel_rows(a, nmax)]
    H = [z[0] for z in joint.extended.extended_hankel(np.array([float(x)]), nmax + 4)]
    Hp = [-H[1]] + [(H[n - 1] - H[n + 1]) * 0.5 for n in range(1, nmax + 1)]
    weights = [1] + [2] * nmax
    pressure = [weights[n] * H[n] for n in range(nmax + 1)]
    transverse = [
        weights[n] * (Hp[n] / const(x) - H[n] * const(F(n) ** 2 / x**2))
        for n in range(nmax + 1)
    ]
    normal = [weights[n] * Hp[n] for n in range(nmax + 1)]

    def signed_hankel(k):
        return H[k] if k >= 0 else (-1) ** (-k) * H[-k]

    fourth = [
        sum((signed_hankel(n - 4 + 2 * j) * comb(4, j) for j in range(5)), Cx(Iv(0)))
        * const(F(wt, 16))
        for n, wt in enumerate(weights)
    ]
    sn, cs = w.wall.trig(const(x))
    plane = Cx(cs, sn)
    det = pressure[0] * transverse[1] - pressure[1] * transverse[0]
    assert det.abslo() > 0

    def evaluate(t):
        b = [Cx(const(F(q, 2**75)), const(F(r, 2**75))) for q, r in free]
        b[0] = b[0] + t
        u = -plane - sum((v * z for v, z in zip(pressure[2:], b)), Cx(Iv(0)))
        yy = -sum((v * z for v, z in zip(transverse[2:], b)), Cx(Iv(0)))
        b = [
            (u * transverse[1] - yy * pressure[1]) / det,
            (yy * pressure[0] - u * transverse[0]) / det,
            *b,
        ]
        optical = Iv(0)
        Q = Iv(0)
        C = Cx(Iv(0))
        for n, (z, wt) in enumerate(zip(b, weights)):
            lin = z.timesi(-n)
            optical = optical + wt * (z.abs2() + lin.re)
            Q = Q + wt * (-s[n] * z.abs2() + lin.im)
            C = C + wt * (z * z * Cx(s[n], Iv(-1)) - z.timesi(n + 1))
        ux = plane.timesi() + sum((c * z for c, z in zip(normal, b)), Cx(Iv(0)))
        uyyyy = sum((co * z for co, z in zip(fourth, b)), Cx(Iv(0)))
        obstruction = ux.re * uyyyy.im - ux.im * uyyyy.re
        return optical, Q + Iv(C.absup()), ux.abslo(), obstruction

    eps = 2.0**-29
    l = evaluate(Iv(-eps))[0]
    r = evaluate(Iv(eps))[0]
    _, phase, ux, obstruction = evaluate(Iv(-eps, eps))
    assert l.hi < 0 < r.lo or r.hi < 0 < l.lo
    assert phase.hi < 0 and ux > 0
    assert obstruction.lo > 0 or obstruction.hi < 0
    print(
        f"Offset {offset}, Q+|C| upper {phase.hi:.10g}, |U_x| lower {ux:.8g}, optical endpoint midpoints {l.mid():.6g}, {r.mid():.6g}, fourth obstruction in [{obstruction.lo:.7g}, {obstruction.hi:.7g}]."
    )


if __name__ == "__main__":
    w.wall.verify_constants()
    for data in json.loads(Path(__file__).with_suffix(".json").read_text()):
        verify(data)
