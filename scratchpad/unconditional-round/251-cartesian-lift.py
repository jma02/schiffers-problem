"""Certify the unsigned rear contact rectangle with endpoint interpolation."""

import argparse
import json
import sys
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
pair = import_module("244-paired-graph")


@cache
def bank():
    rows = json.loads(Path(__file__).with_name("251-cartesian-rows.json").read_text())[
        str(float(pair.A))
    ]
    base = pair.lib.BASE_BANK(pair.A, 0, 1)
    return pair.lib.augment(
        pair.A, tuple(z[:0] for z in base), [[v / 16 for v in row] for row in rows]
    )


def proposals(data, rho):
    C, S, p = map(pair.mid, data[:3])
    tr = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1 - rho, -rho]])
    C, S, p = tr @ C, tr @ S, tr @ p
    ph, lx, ly, t, h, g, aa, bb, off, _, _, mu, budget = bank()
    mid = pair.mid
    m0 = p[None, :] + mid(mu) @ C[:, 1:].T
    sc = mid(ph)[:, None] * C[:, 0]
    mm = np.stack([m0, sc, 1j * sc], axis=-1)
    D = np.stack([mm.real, mm.imag], axis=2).reshape(len(sc), 6, 3)
    sy = np.hstack((C[:, 1:], S[:, 1:]))[None] * mid(ph)[:, None, None]
    X = np.stack((sy.real, sy.imag), axis=2).reshape(len(sc), 6, -1)
    Y = np.stack((-sy.imag, sy.real), axis=2).reshape(X.shape)
    u, z = mid(t) ** 2 + (mid(h) * mid(g)) ** 2, mid(h) ** 2
    v = z * mid(g)
    u, v, z = [np.tile(k, (1, 2))[:, None, :] for k in (u, v, z)]
    G = (X * u + Y * v) @ X.swapaxes(-1, -2) + (X * v + Y * z) @ Y.swapaxes(-1, -2)
    V = np.linalg.solve(G, D)
    base = np.array(
        [
            [-mid(budget), mid(lx)[:, 0], mid(ly)[:, 0]],
            [mid(lx)[:, 0], mid(aa), mid(off)],
            [mid(ly)[:, 0], mid(off), mid(bb)],
        ]
    ).transpose(2, 0, 1)
    scores = np.linalg.eigvalsh(base + D.swapaxes(-1, -2) @ V)[:, 0]
    for i in np.argsort(-scores)[:4]:
        if scores[i] > 0:
            yield i, np.vstack([V[i, ::2] - 1j * V[i, 1::2], np.zeros((3, 3))])


def solve(cell, limit):
    x, x1, e, e1 = cell
    loc = pair.location(*cell)
    pts = [pair.prepare(p, p) for p in pair.corners(*cell)]
    pre = pair.prepare(loc, loc)

    @cache
    def features(i):
        sets = [pair.features(z, i) for z in pts]

        def stack(j):
            return tuple(
                np.stack([f[j][k] for f in sets])[:, None, :, :] for k in range(2)
            )

        return stack(0), stack(1), *sets[0][2:]

    center = pair.location((x + x1) / 2, (x + x1) / 2, (e + e1) / 2, (e + e1) / 2)
    todo = [(pair.cell_lower(cell), 1.0, 0)]
    leaves = 0
    while todo:
        a, b, lev = todo.pop()
        if any(
            pair.quick(pre, features(i), v, [a, b], [0.0, 0.0])
            for i, v in proposals(center, (a + b) / 2)
        ):
            leaves += 1
            continue
        if lev == limit:
            return False, leaves
        m = (a + b) / 2
        todo.extend([(m, b, lev + 1), (a, m, lev + 1)])
    return True, leaves


def run(a, extra, order):
    pair.A = a
    pair.setup()
    pair.ORDER = pair.w.wall.ORDER = order
    assert pair.w.jets.wall.ORDER == order
    pair.w.jets.tail_table.cache_clear()
    pair.lib.BASE_BANK.cache_clear()
    pair.bank = bank
    x, x1 = F(-321, 128), F(-5, 2)
    roof = pair.spline.roof.expanded_rows()
    # Concavity puts the graph above its endpoint minimum; use one polygon cap.
    top = min(max((c - u * z) / v for z in (x, x1)) for u, v, c in roof if v > 0) - min(
        pair.spline.graph(z)[0] for z in (x, x1)
    )
    top = F((top * 1024).__ceil__(), 1024)
    bottom = F(1, 16) + extra
    low = min(pair.spline.graph(z)[0] for z in (x, x1)) + bottom
    slopes = [pair.spline.graph(z)[1] for z in (x, x1)]
    assert min(slopes) > 0 and low > 0 and x1 < 0
    assert (low - min(slopes) * x1) ** 2 > a * a * (1 + max(slopes) ** 2)
    assert bottom < top
    todo = [((x, x1, bottom, top), 0)]
    num = leaves = 0
    while todo:
        cell, k = todo.pop()
        ok, count = solve(cell, 12)
        if ok:
            num += 1
            leaves += count
            print("Accepted", *[str(v) for v in cell], count, flush=True)
            continue
        if k >= 17:
            raise ValueError(f"Unresolved Cartesian rectangle {cell}")
        j = 2 if cell[3] - cell[2] > cell[1] - cell[0] else 0
        u = list(cell)
        v = list(cell)
        u[j + 1] = v[j] = (cell[j] + cell[j + 1]) / 2
        todo.extend([(tuple(v), k + 1), (tuple(u), k + 1)])
    print(
        "Certified",
        a,
        extra,
        "Cartesian cells",
        num,
        "curvature cells",
        leaves,
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--radius", type=F, default=F(447, 200), choices=[F(447, 200), F(56, 25)]
    )
    parser.add_argument("--extra", type=F)
    parser.add_argument("--order", type=int, default=32, choices=[24, 32])
    args = parser.parse_args()
    extra = args.extra
    if extra is None:
        extra = F(7, 256) if args.radius == F(447, 200) else F(41, 512)
    run(args.radius, extra, args.order)
