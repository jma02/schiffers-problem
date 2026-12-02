"""Outward joint monopole comparison on independently curved opposite graph patches."""

import argparse
import itertools
import sys
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
spline = import_module("237-native-radius")
lib = import_module("216-shared-supports")
jet = lib.m
w, Iv, Cx, const = jet.w, jet.Iv, jet.Cx, jet.const
fit = lib.fit
A = F(223, 100)
ORDER = 24


def pack(items):
    if isinstance(items[0], Cx):
        return Cx(pack([v.re for v in items]), pack([v.im for v in items]))
    return Iv(np.stack([v.lo for v in items]), np.stack([v.hi for v in items]))


def mid(v):
    return jet.mid(v) if isinstance(v, Cx) else v.mid()


@cache
def bank():
    orig = lib.BASE_BANK(A, 0, 1)
    rows = [
        (32 * l, e, 16 * k)
        for l in (4, 5, 6, 8, 12)
        for e in (51, 90, 128, 166)
        for k in (4, 6, 8, 10, 12)
    ]
    return lib.augment(A, tuple(z[:0] for z in orig), rows)


def interval(a, b):
    return Iv(const(a).lo, const(b).hi)


@cache
def location(xlo, xhi, elo, ehi):
    # The 237 spline, including its three one-sided corrections, is concave.
    xm = (xlo + xhi) / 2
    ym, sm, _ = spline.graph(xm)
    yl, sl, _ = spline.graph(xlo)
    yr, sr, _ = spline.graph(xhi)
    x = interval(xlo, xhi)
    y = interval(min(yl, yr) + elo, ym + abs(sm) * (xhi - xlo) / 2 + ehi)
    r = (x.sqr() + y.sqr()).sqrt()
    nx = interval(-sl, -sr)
    co, si = x / r, y / r
    xc, yc = Iv(x.mid()), Iv(y.mid())
    rc0 = (xc.sqr() + yc.sqr()).sqrt()
    angle = Cx(xc / rc0, yc / rc0)
    turns = [Cx(Iv(1))]
    # Along the straight chord from the midpoint, the angular speed is at most
    # its Cartesian speed divided by the minimum radius of this rectangle.
    azerr = ((x - xc).sqr() + (y - yc).sqr()).sqrt() / Iv(r.lo)
    for n in range(ORDER):
        turns.append(turns[-1] * angle)
    turns = [w.jets.inflate(z, azerr * n) for n, z in enumerate(turns)]
    cn, sn = pack([z.re for z in turns]), pack([z.im for z in turns])
    rc = r.mid()
    rad = Iv((r - Iv(rc)).mag())

    def hankel_at(rc):
        return [v[0] for v in fit.extended_hankel(np.array([rc]), ORDER + 2)]

    central = hankel_at(rc)
    lower = hankel_at(r.lo)
    vals = [
        w.jets.inflate(v, rad * Iv(lower[n + 1].absup()))
        for n, v in enumerate(central[:-1])
    ]
    H = pack(vals[:-1])
    Hp = pack(
        [-vals[1]] + [(vals[n - 1] - vals[n + 1]) * 0.5 for n in range(1, ORDER + 1)]
    )
    beta = co - nx * si
    eta = -si - nx * co
    rn = Iv(np.arange(ORDER + 1)) / r
    diff = beta.sqr() - eta.sqr()
    zero = H * 0
    R = [H, Hp * beta, H * (diff * rn.sqr() - beta.sqr()) - Hp * diff / r, -Hp * eta]
    B = [zero, H * eta * rn, (Hp - H / r) * (2 * beta * eta * rn), H * beta * rn]
    sp, cp = w.wall.trig(x)
    plane = Cx(cp, sp)
    inc = pack([plane, plane.timesi(), -plane, plane.timesi() * nx])
    C = pack([a * cn - b * sn for a, b in zip(R, B)])
    S = pack([a * sn + b * cn for a, b in zip(R, B)])
    g = Iv(nx.mag())
    growth = pack([Iv(1), 2 * (1 + g), 4 * (1 + g.sqr()), 2 * (1 + g)])
    anchor = F(int(float(r.lo) * 16), 16)
    assert float(anchor) <= r.lo
    tail = w.jets.tail_table(A, anchor)
    return C, S, inc, growth, tail


@cache
def corners(xlo, xhi, elo, ehi):
    midx = (xlo + xhi) / 2
    g = spline.graph(midx)[2]
    knots = sorted(
        {*spline.roof.NODES, spline.TIP, F(19, 4), F(43, 8), spline.RIGHT}
    )
    pieces = [xlo, *[v for v in knots if xlo < v < xhi], xhi]
    assert all(spline.graph((l + r) / 2)[2] == g for l, r in itertools.pairwise(pieces))
    curve = const(abs(g))
    sl = const(max(abs(spline.graph(x)[1]) for x in (xlo, xhi)))
    L = (1 + sl.sqr()).sqrt()
    data = location(xlo, xhi, elo, ehi)
    grow, tail = data[3:]
    ym, sm, _ = spline.graph(midx)
    l = spline.graph(xlo)[0]
    r = spline.graph(xhi)[0]
    xx = interval(xlo, xhi)
    yy = interval(min(l, r) + elo, ym + abs(sm) * (xhi - xlo) / 2 + ehi)
    rl = (xx.sqr() + yy.sqr()).sqrt().lo
    H = fit.extended_hankel(np.array([rl]), ORDER + 4)

    def E(M, d):
        def power(v, n):
            p = Iv(1)
            for j in range(n):
                p = p * v
            return p

        A = power(L, d + 2) * M(d + 2) + (1 + 2 * d) * curve * power(L, d) * M(d + 1)
        if d == 2:
            A = A + 2 * curve.sqr() * M(d)
        return (
            const(xhi - xlo).sqr() * A + const(ehi - elo).sqr() * power(L, d) * M(d + 2)
        ) / 8

    def mag(k):
        return pack([Iv(z[0].absup()) for z in H[k : k + ORDER + 1]])

    ez = pack([E(mag, d) for d in (0, 1, 2, 1)])
    ep = pack([E(lambda k: Iv(1), d) for d in (0, 1, 2, 1)])
    return [
        (
            w.jets.inflate(C, ez),
            w.jets.inflate(S, ez),
            w.jets.inflate(p, ep),
            grow,
            tail,
        )
        for x, e in ((xlo, elo), (xlo, ehi), (xhi, elo), (xhi, ehi))
        for C, S, p, *_ in [location(x, x, e, e)]
    ]


def dual(pre, ra, rb):
    # Select real multipliers using midpoints only. All proof arithmetic is in verify().
    C, S, p = pre[:3]
    ph, lx, ly, t, h, g, aa, bb, off, _, _, mu, budget = bank()
    T = transfer(ra, rb)
    C = T @ mid(C)
    S = T @ mid(S)
    p = T @ mid(p)
    m0 = p[None, :] + mid(mu) @ C[:, 1:].T
    sc = mid(ph)[:, None] * C[:, 0][None, :]
    mm = np.stack([m0, sc, 1j * sc], axis=-1)
    D = np.stack([mm.real, mm.imag], axis=2).reshape(len(sc), 12, 3)
    sy = np.hstack((C[:, 1:], S[:, 1:]))[None, :, :] * mid(ph)[:, None, None]
    X = np.stack((sy.real, sy.imag), axis=2).reshape(len(sc), 12, -1)
    Y = np.stack((-sy.imag, sy.real), axis=2).reshape(X.shape)
    u, z = mid(t) ** 2 + (mid(h) * mid(g)) ** 2, mid(h) ** 2
    v = z * mid(g)
    u, v, z = [np.tile(k, (1, 2))[:, None, :] for k in (u, v, z)]
    G = (X * u + Y * v) @ X.swapaxes(-1, -2) + (X * v + Y * z) @ Y.swapaxes(-1, -2)
    eye = np.arange(12)
    G[:, eye, eye] += 1e-12 * np.max(G[:, eye, eye], axis=1)[:, None]
    base = np.array(
        [
            [-mid(budget), mid(lx)[:, 0], mid(ly)[:, 0]],
            [mid(lx)[:, 0], mid(aa), mid(off)],
            [mid(ly)[:, 0], mid(off), mid(bb)],
        ]
    ).transpose(2, 0, 1)
    proposals = []
    for ridge in (0.0, 0.005, 0.025, 0.125):
        reg = G.copy()
        reg[:, eye, eye] += ridge * G[:, eye, eye]
        V = np.linalg.solve(reg, D)
        linear = D.swapaxes(-1, -2) @ V
        score = np.linalg.eigvalsh(
            base + linear + linear.swapaxes(-1, -2) - V.swapaxes(-1, -2) @ G @ V
        )[:, 0]
        rank = np.argsort(-score)[:2]
        proposals.extend((i, V[i, ::2] - 1j * V[i, 1::2]) for i in rank if score[i] > 0)
    return proposals


def transfer(a, b):
    t = np.zeros((6, 8))
    t[0, 0] = t[1, 1] = t[3, 4] = t[4, 5] = 1
    t[2, 2:4] = (1 - a, -a)
    t[5, 6:] = (1 - b, -b)
    return t


def prepare(u, l):
    C, S, p = [
        pack(
            [
                *(a[i] for i in range(4)),
                *(b[i] * (-1 if k == 1 else 1) for i in range(4)),
            ]
        )
        for k, (a, b) in enumerate(zip(u[:3], l[:3]))
    ]
    return C, S, p, (u[3], l[3]), (u[4], l[4])


# Center-radius enclosures for the small dense products. Each reduction below
# has at most 4*ORDER terms. The error allowance is over 40 times gamma_96.
ROUND = 2.0**-40
TINY = 1.0e-275


def bounds(q):
    center = q.mid()
    return center, (q - Iv(center)).mag()


def enclose(center, radius):
    return Iv(
        np.nextafter(center - radius, -np.inf), np.nextafter(center + radius, np.inf)
    )


def product(a, b):
    x, e = a
    y, f = b
    assert x.shape[-1] <= 4 * ORDER
    center = x @ y
    radius = (abs(x) @ f + e @ abs(y) + e @ f + ROUND * (abs(x) @ abs(y))) * (
        1 + ROUND
    ) + TINY
    assert np.all(np.isfinite(center)) and np.all(np.isfinite(radius))
    return center, radius


def transpose(q):
    return tuple(x.swapaxes(-1, -2) for x in q)


def vstack(a):
    return Iv(
        np.concatenate([v.lo for v in a], axis=0),
        np.concatenate([v.hi for v in a], axis=0),
    )


def features(pre, row):
    C, S, p, _, _ = pre
    ph, lx, ly, t, h, g, aa, bb, off, inv, half, _, _ = [z[row] for z in bank()]

    def real_rows(a):
        shape = (2 * a.re.lo.shape[0], *a.re.lo.shape[1:])
        return Iv(
            np.stack([a.re.lo, a.im.lo], axis=1).reshape(shape),
            np.stack([a.re.hi, a.im.hi], axis=1).reshape(shape),
        )

    K = []
    for cosine, cols in enumerate((C, S)):
        a = cols[:, 1:] * ph
        X = real_rows(a)
        Y = real_rows(a.timesi())
        e = Iv(np.array([1, 0, 0])[:, None]) if cosine == 0 else Iv(np.zeros((3, 1)))
        X = vstack([e * lx[1:], X])
        Y = vstack([e * ly[1:], Y])
        K.extend([X * t, (Y + g * X) * h])
    K = Iv(
        np.concatenate([z.lo for z in K], axis=1),
        np.concatenate([z.hi for z in K], axis=1),
    )
    m = C[:, 0] * ph
    D = pack([real_rows(p), real_rows(m), real_rows(m.timesi())])
    D = Iv(D.lo.T, D.hi.T)
    M = pack(
        [pack([Iv(0), lx[0], ly[0]]), pack([lx[0], aa, off]), pack([ly[0], off, bb])]
    )
    return bounds(K), bounds(D), M, inv, half


def quick(pre, feat, V, ra, rb):
    K, D, M, inv, half = feat
    ra, rb = Iv(np.asarray(ra)[:, None]), Iv(np.asarray(rb)[:, None])
    size = len(ra.lo)
    # One common real six-reading dual at all four corners. First axis is corner.
    Z = []
    norm = Iv(np.zeros((size, 3)))
    for k, rho in enumerate((ra, rb)):
        v = w.boxed(V[3 * k : 3 * k + 3])
        f = [
            v[0, None, :] * Iv(np.ones((size, 1))),
            v[1, None, :] * Iv(np.ones((size, 1))),
            v[2, None, :] * (1 - rho),
            v[2, None, :] * (-rho),
        ]
        grow = Iv(0)
        for i, coef in enumerate(f):
            grow = grow + Iv(coef.absup()) * pre[3][k][i]
            Z.extend([coef.re, -coef.im])
        norm = norm + grow * pre[4][k][2, 4].sqrt()
    E = Iv(np.broadcast_to(np.eye(3), (size, 3, 3)))
    norm = norm + half * pre[4][0][0, 0].sqrt() * Iv(np.array([1, 0, 0]))
    W = pack(Z)
    W = Iv(W.lo.transpose(1, 0, 2), W.hi.transpose(1, 0, 2))
    Z = Iv(np.concatenate([E.lo, W.lo], axis=1), np.concatenate([E.hi, W.hi], axis=1))
    B = bounds(W)
    KP = product(transpose(K), bounds(Z))
    cost = enclose(*product(transpose(KP), KP))
    linear = enclose(*product(transpose(B), D))
    H = (
        M
        + linear
        + Iv(linear.lo.swapaxes(-2, -1), linear.hi.swapaxes(-2, -1))
        - cost
        - 3 * inv * E * norm.sqr()[:, None, :]
    )
    # Transform by a binary64 numerical eigenbasis, verified by diagonal dominance.
    ev = H.mid()
    _, rot = np.linalg.eigh(ev)
    rot = (rot, np.zeros_like(rot))
    test = enclose(*product(transpose(rot), product(bounds(H), rot)))
    for j in range(3):
        if np.any(
            (
                test[..., j, j]
                - sum((Iv(test[..., j, k].mag()) for k in range(3) if k != j), Iv(0))
            ).lo
            <= 0
        ):
            return False
    # Congruence is positive definite, hence the square congruence factor is invertible.
    return True


def certify(u, l, lower, limit=14, boxes=None, upper=1.0):
    pre = prepare(u, l)

    @cache
    def features_for(i):
        if boxes is None:
            return features(pre, i)
        sets = [features(pair, i) for pair in boxes]

        def stack(j):
            return tuple(
                np.stack([f[j][k] for f in sets])[:, None, :, :] for k in range(2)
            )

        return stack(0), stack(1), *sets[0][2:]

    stack = [(lower, upper, lower, upper, 0)]
    passed = 0
    deepest = 0
    while stack:
        a, b, c, d, k = stack.pop()
        deepest = max(deepest, k)
        candidates = dual(pre, (a + b) / 2, (c + d) / 2)
        if any(
            quick(pre, features_for(i), v, [a, a, b, b], [c, d, c, d])
            for i, v in candidates
        ):
            passed += 1
            continue
        if k == limit:
            raise RuntimeError(f"unresolved curvature rectangle {(a, b, c, d)}")
        if k % 2 == 0:
            stack.extend([(a, (a + b) / 2, c, d, k + 1), ((a + b) / 2, b, c, d, k + 1)])
        else:
            stack.extend([(a, b, c, (c + d) / 2, k + 1), (a, b, (c + d) / 2, d, k + 1)])
    return passed, deepest


@cache
def setup():
    global w, Iv, Cx, const
    spline.configure(A, True, "237-weights.json")
    spline.region(False)
    w = jet.w
    Iv, Cx, const = w.Iv, w.Cx, w.const
    w.wall.verify_constants()
    assert w.wall.ORDER == ORDER


def cell_lower(cell):
    xlo, xhi, _, _ = cell
    curve = spline.graph((xlo + xhi) / 2)[2]
    m = max(abs(spline.graph(xx)[1]) for xx in (xlo, xhi))
    return float((-curve * 512 / (1 + m * m - curve)).__floor__() / 512)


def solve_cells(task):
    setup()
    a, b = task
    pa = corners(*a)
    pb = corners(*b)
    sets = [prepare(x, y) for x in pa for y in pb]
    try:
        leaves, depth = certify(
            location(*a), location(*b), min(cell_lower(a), cell_lower(b)), boxes=sets
        )
    except RuntimeError:
        return None
    return leaves, depth


def chart(center, width, offset, workers):
    from concurrent.futures import ProcessPoolExecutor
    from itertools import combinations_with_replacement

    a, b = center - width, center + width
    nodes = sorted(
        {
            a,
            b,
            *[
                v
                for v in [
                    *spline.roof.NODES,
                    spline.TIP,
                    F(19, 4),
                    F(43, 8),
                    spline.RIGHT,
                ]
                if a < v < b
            ],
        }
    )
    # Start with one cell per spline panel. Split a single side of each open
    # product; symmetry permits canonical ordering of reflected sides.
    cells = [(i, j, -offset, offset) for i, j in itertools.pairwise(nodes)]
    todo = set(combinations_with_replacement(cells, 2))
    total = 0
    leaves = 0
    depth = 0
    with ProcessPoolExecutor(workers) as pool:
        for gen in range(22):
            todo = sorted(z for z in todo if z[0][3] + z[1][3] >= 0)
            if not todo:
                break
            results = list(pool.map(solve_cells, todo, chunksize=1))
            nxt = set()
            for (ca, cb), res in zip(todo, results):
                if res is not None:
                    total += 1
                    leaves += res[0]
                    depth = max(depth, res[1])
                    continue
                candidates = [
                    (box[axis + 1] - box[axis], side, axis)
                    for side, box in enumerate((ca, cb))
                    for axis in (0, 2)
                ]
                _, side, axis = max(candidates)
                target = (ca, cb)[side]
                other = (cb, ca)[side]
                left = list(target)
                right = list(target)
                left[axis + 1] = right[axis] = (target[axis] + target[axis + 1]) / 2
                for child in (left, right):
                    nxt.add(tuple(sorted((tuple(child), other))))
            print(
                f"Generation {gen}, products {len(todo)}, cumulative accepted {total}, curvature leaves {leaves}, remaining {len(nxt)}",
                flush=True,
            )
            todo = nxt
    if todo:
        raise RuntimeError("unresolved spatial products")
    print("Certified", center, width, offset, total, leaves, depth, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--corners", action="store_true")
    parser.add_argument("--cover", action="store_true")
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--center", type=F, default=F(17, 5))
    parser.add_argument("--width", type=F, default=F(1, 128))
    parser.add_argument("--offset", type=F, default=F(1, 128))
    args = parser.parse_args()
    setup()
    x = args.center
    v = args.width
    z = args.offset
    if args.cover:
        chart(x, v, z, args.workers)
    else:
        cell = (x - v, x + v, -z, z)
        loc = location(*cell)
        points = corners(*cell)
        start = cell_lower(cell)
        boxes = (
            [prepare(a, b) for a in points for b in points] if args.corners else None
        )
        print(
            "independent locations",
            x,
            v,
            z,
            "rho >=",
            start,
            "curvature leaves/depth",
            certify(loc, loc, start, boxes=boxes),
            flush=True,
        )
