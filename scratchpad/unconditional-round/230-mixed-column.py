"""A rank-two average passes every unrestricted native phase test at the lift contact."""

import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
roof = import_module("223-curved-refinement")
base = import_module("217-axial-pair")
Cx, Iv, const = base.Cx, base.Iv, base.const
N = 10
# Exact dyadic coefficients, excluding the solved-for monopole and first dipoles.
DATA = {
    "mean": [
        (13860240866972, 3117480585093),
        (-4245075413447, 6610547688692),
        (-3249924365100, -1928019006169),
        (95033915692, -255381648664),
        (29884426189, 32113479919),
        (2164316851, 6415384875),
        (43567599, 321217941),
        (-10770217, -21821128),
        (-1153697, -3760660),
        (-156457466320, -1961675557080),
        (3523035248931, 3681307401605),
        (-1749341235848, 509592189390),
        (-311842746464, -363231035682),
        (-12210460745, -46665827722),
        (941093456, 94186603),
        (201133819, 513893340),
        (12256018, 46077778),
        (-136226, 482187),
    ],
    "delta": [
        (-137634200538, -900298814766),
        (397711481155, -539089476197),
        (-209965537735, 150483256669),
        (-3002359200, 34592589274),
        (18071566927, 2845022138),
        (2904670205, -53449230),
        (117794394, -33189708),
        (-13912017, -3094950),
        (-1933706, -97682),
        (1157890083255, 2087636554042),
        (-78454395706, 171740706397),
        (-240235701001, -3300893405),
        (-148541384685, 14406659632),
        (-16611288898, 3885614117),
        (557775770, 475535325),
        (271746791, 24311830),
        (21414460, -727516),
        (9375, -200008),
    ],
}


def det(c):
    return (
        c[0][0] * (c[1][1] * c[2][2] - c[1][2] * c[2][1])
        - c[0][1] * (c[1][0] * c[2][2] - c[1][2] * c[2][0])
        + c[0][2] * (c[1][0] * c[2][1] - c[1][1] * c[2][0])
    )


def wall():
    x = F(141, 64)
    y, slope, curv = roof.reference_graph(x)
    nx = -slope
    rho = F(1, 8)
    assert rho / (1 - rho) > -curv / (1 + slope * slope)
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


def column(data, targets, cols):
    solved = (0, 1, N + 1)
    fix = [j for j in range(2 * N + 1) if j not in solved]
    vals = [Cx(Iv(0)) for i in range(2 * N + 1)]
    rhs = list(targets)
    for j, (x, y) in zip(fix, data, strict=True):
        vals[j] = Cx(const(F(x, 2**44)), const(F(y, 2**44)))
        rhs = [v - t * vals[j] for v, t in zip(rhs, cols[j])]
    matrix = [cols[j] for j in solved]
    div = det(matrix)
    assert div.abslo() > 0
    for q, j in enumerate(solved):
        M = matrix.copy()
        M[q] = rhs
        vals[j] = det(M) / div
    return vals


def run():
    base.w.wall.verify_constants()
    cols, rhs = wall()
    mu = column(DATA["mean"], rhs, cols)
    change = column(DATA["delta"], [Cx(Iv(0))] * 3, cols)
    s = [
        Iv(const(y[0]).lo, const(y[1]).hi) / Iv(const(j[0]).lo, const(j[1]).hi)
        for j, y in base.w.trace.bessel_rows(F(56, 25), N)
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
    assert score.hi < const(F(-1098, 1000)).lo and upper.hi < const(F(-3982, 10000)).lo
    print(
        "t squared",
        rate.lo,
        rate.hi,
        "Q+|C| upper",
        score.hi,
        "normalized eigenvalue upper",
        upper.hi,
    )


if __name__ == "__main__":
    run()
