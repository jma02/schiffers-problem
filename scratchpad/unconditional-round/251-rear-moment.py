"""Rank-two moments rule out any unsigned single completed comparison row."""

import json
import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
reference = import_module("230-mixed-column")
guard = import_module("245-translated-enclosure")
base = reference.base
Iv, Cx, const = base.Iv, base.Cx, base.const


def wall(x, y, slope, rho, N):
    nx = -slope
    r = (const(x).sqr() + const(y).sqr()).sqrt()
    angle = Cx(const(x), const(y)) / r
    sn, cn = base.w.wall.trig(const(x))
    plane = Cx(cn, sn)
    rm = r.mid()
    Hs = base.extended.extended_hankel(np.array([rm]), N + 3)
    left = base.extended.extended_hankel(np.array([r.lo]), N + 3)
    eps = Iv((r - Iv(rm)).mag())
    h = []
    unit = [Cx(Iv(1))]
    for n in range(N + 3):
        h.append(base.w.jets.inflate(Hs[n][0], eps * Iv(left[n + 1][0].absup())))
        unit.append(unit[-1] * angle)

    def expmode(n):
        if n >= 0:
            return h[n] * unit[n]
        return h[-n] * base.conj(unit[-n]) * (-1 if n % 2 else 1)

    a = Cx(const(F(1, 2)), const(-nx / 2))
    b = Cx(const(F(-1, 2)), const(-nx / 2))
    c = Cx(const(nx / 2), const(F(1, 2)))
    d = Cx(const(-nx / 2), const(F(1, 2)))

    def jets(n):
        t = a * expmode(n - 1) + b * expmode(n + 1)
        v = c * expmode(n - 1) + d * expmode(n + 1)
        tt = a * a * expmode(n - 2) + 2 * a * b * expmode(n) + b * b * expmode(n + 2)
        return (expmode(n), t, tt * const(1 - rho) - v * const(rho))

    cos, sin = [], []
    for n in range(N + 1):
        aa, bb = jets(n), jets(-n)
        w = 1 + (n > 0)
        sign = (-1) ** n
        cos.append([(u + v * sign) * (w / 2) for u, v in zip(aa, bb)])
        if n:
            sin.append([((u - v * sign) * (w / 2)).timesi(-1) for u, v in zip(aa, bb)])
    rhs = [-plane, -plane.timesi(), plane * Cx(const(1 - rho), const(rho * nx))]
    return cos + sin, rhs


def column(data, targets, cols, N):
    det = reference.det
    solved = (0, 1, N + 1)
    fix = [j for j in range(2 * N + 1) if j not in solved]
    vals = [Cx(Iv(0)) for i in range(2 * N + 1)]
    rhs = list(targets)
    for j, (x, y) in zip(fix, data, strict=True):
        vals[j] = Cx(const(F(x, 2**78)), const(F(y, 2**78)))
        rhs = [v - t * vals[j] for v, t in zip(rhs, cols[j])]
    matrix = [cols[j] for j in solved]
    div = det(matrix)
    assert div.abslo() > 0
    for q, j in enumerate(solved):
        M = matrix.copy()
        M[q] = rhs
        vals[j] = det(M) / div
    return vals


def run(DATA):
    N = DATA["order"]
    a = F(*DATA["a"])
    extra = F(*DATA["extra"])
    rho = F(*DATA["rho"])
    x = F(*DATA.get("x", [-5, 2]))
    y, sl, _ = guard.lifted_graph(x)
    cv = guard.lifted_graph(x - F(1, 10000))[2]
    shape = DATA.get("shape", "base")
    if shape in ("narrow", "long"):
        u = F(1, 40)
        v, c = (F(1, 40), F(1, 4)) if shape == "narrow" else (F(1, 8), F(3, 10))
        dx = x + F(101, 40)
        assert u < dx < u + v
        y += c * u * (u + v - dx) ** 2 / (2 * v)
        sl -= c * u * (u + v - dx) / v
        cv += c * u / v
    assert y + extra < min(
        (c - u * x) / v for u, v, c in guard.ORIGINAL_ROWS() if v > 0
    )
    assert rho / (1 - rho) > -cv / (1 + sl * sl)
    base.w.wall.verify_constants()
    cols, rhs = wall(x, y + extra, sl, rho, N)
    mu = column(DATA["mean"], rhs, cols, N)
    change = column(DATA["delta"], [Cx(Iv(0))] * 3, cols, N)
    s = [
        Iv(const(y[0]).lo, const(y[1]).hi) / Iv(const(j[0]).lo, const(j[1]).hi)
        for j, y in base.w.trace.bessel_rows(a, N)
    ]
    zero = Cx(Iv(0))
    O = Iv(0)
    P = Iv(0)
    for j, (n, b, g) in enumerate(zip([*range(N + 1), *range(1, N + 1)], mu, change)):
        w = 1 + (n > 0)
        O = O + (b.abs2() + (b.timesi(-n).re if j <= N else Iv(0))) * w
        P = P + g.abs2() * w
    rate = -O / P
    assert rate.lo > 0 and change[0].abslo() > 0
    Q = Iv(0)
    C = zero
    for j, (n, b, g) in enumerate(zip([*range(N + 1), *range(1, N + 1)], mu, change)):
        w = 1 + (n > 0)
        Q = (
            Q
            + (
                -s[n] * (b.abs2() + rate * g.abs2())
                + (b.timesi(-n).im if j <= N else Iv(0))
            )
            * w
        )
        C = (
            C
            + (
                (b * b + g * g * rate) * Cx(s[n], Iv(-1))
                - (b.timesi(n + 1) if j <= N else zero)
            )
            * w
        )
    score = Q + Iv(C.absup())
    norm = 1 + mu[0].abs2() + rate * change[0].abs2()
    upper = score / norm
    assert upper.hi < 0
    print(
        a,
        shape,
        x,
        extra,
        rho,
        "Q+|C| upper",
        score.hi,
        "maximum lambda_min upper",
        upper.hi,
    )


if __name__ == "__main__":
    guard.configure()
    for z in json.loads(Path(__file__).with_name("251-moment-data.json").read_text()):
        run(z)
