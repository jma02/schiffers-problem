"""Verify the same finite outgoing wave at two or four curved contacts."""

import json
import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
joint = import_module("217-axial-pair")
w, Cx, Iv, const = joint.w, joint.Cx, joint.Iv, joint.const


def solve(matrix, rhs):
    """Fraction elimination in the Chebyshev interpolation matrix, interval right side."""
    rows = [v.copy() for v in matrix]
    b = rhs.copy()
    for j in range(len(b)):
        pivot = next(i for i in range(j, len(b)) if rows[i][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        b[j], b[pivot] = b[pivot], b[j]
        fac = rows[j][j]
        rows[j] = [x / fac for x in rows[j]]
        b[j] = b[j] * const(1 / fac)
        for i in range(len(b)):
            if i == j:
                continue
            fac = rows[i][j]
            rows[i] = [u - fac * v for u, v in zip(rows[i], rows[j])]
            b[i] = b[i] - b[j] * const(fac)
    return b


def check(data):
    a, radius, X = (F(*data[k]) for k in ("radius", "h", "X"))
    q = data["q"]
    raw = data["free"]
    N = 2 * q + len(raw) - 1

    def box(v):
        return Iv(const(v[0]).lo, const(v[1]).hi)

    assert F.from_float(float(radius)) == radius
    H = [h[0] for h in joint.extended.extended_hankel(np.array([float(radius)]), N + 1)]
    weights = [1] + [2] * N
    ratio = [box(y) / box(j) for j, y in w.trace.bessel_rows(a, N)]

    def cheb(xx):
        T = [[F(1)] + [F(0)] * (q - 1), [xx, F(1)] + [F(0)] * (q - 2)]
        for n in range(1, N):
            T.append(
                [
                    2 * xx * T[n][k] + (2 * k * T[n][k - 1] if k else 0) - T[n - 1][k]
                    for k in range(q)
                ]
            )
        return T

    coords = (X, -X)
    T = [cheb(xx) for xx in coords]
    plane = []
    for xx in coords:
        sn, cs = w.wall.trig(const(radius * xx))
        plane.append(Cx(cs, sn))
    rows = [[T[i][n][k] for n in range(N + 1)] for i in range(2) for k in range(q)]
    rhs = [-plane[i].timesi(k) * const(radius**k) for i in range(2) for k in range(q)]

    def evaluate(t):
        fixed = [Cx(const(F(x, 2**70)), const(F(y, 2**70))) for x, y in raw]
        fixed[0] = fixed[0] + t
        reduced = [
            v
            - sum(
                (
                    H[n] * z * const(weights[n] * row[n])
                    for n, z in enumerate(fixed, 2 * q)
                ),
                Cx(Iv(0)),
            )
            for row, v in zip(rows, rhs)
        ]
        coeff = solve([row[: 2 * q] for row in rows], reduced)
        b = [z / (H[n] * weights[n]) for n, z in enumerate(coeff)] + fixed
        optical = Iv(0)
        energy = Iv(0)
        moment = Cx(Iv(0))
        for n, (v, s, wgt) in enumerate(zip(b, ratio, weights)):
            lin = v.timesi(-n)
            optical = optical + (v.abs2() + lin.re) * wgt
            energy = energy + (-s * v.abs2() + lin.im) * wgt
            moment = moment + (v * v * Cx(s, Iv(-1)) - v.timesi(n + 1)) * wgt
        normals = []
        for i, xx in enumerate(coords):
            v = plane[i].timesi() * const(xx)
            for n, z in enumerate(b):
                dh = -H[1] if n == 0 else (H[n - 1] - H[n + 1]) * 0.5
                v = v + dh * z * const(weights[n] * T[i][n][0])
            normals.append(v.abslo())
        return optical, energy + Iv(moment.absup()), min(normals)

    dt = 2.0**-28
    left = evaluate(Iv(-dt))[0]
    right = evaluate(Iv(dt))[0]
    _, phase, normal = evaluate(Iv(-dt, dt))
    assert left.hi < 0 < right.lo or right.hi < 0 < left.lo
    assert phase.hi < 0 and normal > 0
    print(
        f"h={radius}, X={X}, q={q}, Q+|C| upper {phase.hi:.6g}, radial derivative lower {normal:.6g}, optical endpoints {left.mid():.6g}, {right.mid():.6g}"
    )


if __name__ == "__main__":
    w.wall.verify_constants()
    for case in json.loads(
        Path(__file__).with_name("244-common-columns.json").read_text()
    ):
        check(case)
