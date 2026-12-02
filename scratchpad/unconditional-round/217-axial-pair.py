"""Exclude balanced opposing axial supports of large width near the incidence axis."""

import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import cache, lru_cache
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
extended = import_module("208-fitted-polygon")
base = extended.polygon.walls
w = base.wall.load_file("182-real-jets")
w.wall.ORDER = 24
w.wall.hankel = extended.extended_hankel
Iv, Cx, const = w.Iv, w.Cx, w.const
conj = w.jets.conj
RADIUS = F(227, 100)
WIDTH = F(631, 64)
LEFT, RIGHT = F(21, 4), F(57, 8)
N = w.wall.ORDER
LAMS = [8, 10, 12, 16, 24, 32, 48, 64]
TILT = F(0)
ROUND = 2.0**-40


def isum(q):
    """Pairwise interval sum, padding an odd final entry with exact zero."""
    lo, hi = q.lo, q.hi
    while lo.shape[-1] > 1:
        if lo.shape[-1] % 2:
            zeros = np.zeros_like(lo[..., :1])
            lo = np.concatenate((lo, zeros), axis=-1)
            hi = np.concatenate((hi, zeros), axis=-1)
        lo = np.nextafter(lo[..., ::2] + lo[..., 1::2], -np.inf)
        hi = np.nextafter(hi[..., ::2] + hi[..., 1::2], np.inf)
    return Iv(lo[..., 0], hi[..., 0])


def ball(q):
    x, y = q.re.mid(), q.im.mid()
    dx = (q.re - Iv(x)).mag()
    dy = (q.im - Iv(y)).mag()
    return x + 1j * y, (Iv(dx).sqr() + Iv(dy).sqr()).sqrt().hi


@lru_cache(maxsize=1)
def weights():
    b = w.trace.bessel_rows(RADIUS, N)
    assert all(j[0] > 0 for j, _ in b) and 2 * N / RADIUS > 2
    s = w.pack(
        [
            Iv(const(y[0]).lo, const(y[1]).hi) / Iv(const(j[0]).lo, const(j[1]).hi)
            for j, y in b
        ]
    )
    lam = np.array(LAMS)
    t = Iv(lam[:, None]) - s
    assert np.all(t.lo > 0) and b[-1][1][1] < b[-2][1][0] < 0
    q = Iv(1.0 + (np.arange(N + 1) > 0)) / t
    ell = (
        Cx(Iv(lam[:, None]), Iv(-np.ones((len(lam), 1))))
        * 0.5
        * w.boxed((-1j) ** np.arange(N + 1))
    )
    mu = -conj(ell) * q
    return q, mu, ell


def data(indices, nr, nt, side):
    cells, rev = np.unique(indices, return_inverse=True)
    lo = 2.5 + 29.5 * cells / nr
    step = 29.5 / nr
    rr = np.stack((lo, lo + step), axis=1)
    h = extended.extended_hankel(rr.ravel(), N + 4)
    angle = w.wall.PI * const(F(2, nt))
    assert angle.hi < 0.25
    radial_error = Iv(step).sqr() / 8
    # Tensor linear interpolation in r and theta across [-angle,angle].
    angular_error = (angle * 2).sqr() / 8

    @cache
    def harmonic(k, sine):
        sn, cn = w.wall.trig(angle * k)
        if side < 0:
            sn = sn * ((-1) ** (k + 1))
            cn = cn * ((-1) ** k)
        return h[abs(k)] * (-1 if k < 0 and k % 2 else 1) * (sn if sine else cn)

    sets = []
    for sine in (False, True):
        vals = [[], [], []]
        errs = [[], [], []]
        for n in range(N + 1):
            raw = [
                harmonic(n, sine),
                -(harmonic(n - 2, sine) + 2 * harmonic(n, sine) + harmonic(n + 2, sine))
                * 0.25,
                (harmonic(n - 1, sine) - harmonic(n + 1, sine)) * (side * 0.5),
            ]
            for j, (d, v) in enumerate(zip((0, 2, 1), raw)):
                z, eps = ball(v)
                mag = Iv(h[n + d].absup().reshape(-1, 2)[:, 0, None])
                dd = Iv(h[n + d + 2].absup().reshape(-1, 2)[:, 0, None])
                error = radial_error * dd + angular_error * (n + d) ** 2 * mag
                if d:
                    error = error + const(TILT) * mag
                vals[j].append(z.reshape(-1, 2))
                errs[j].append((Iv(eps.reshape(-1, 2)) + error).hi)
        sets.extend(
            np.stack([np.stack(q, axis=-1) for q in col], axis=2)[rev]
            for col in (vals, errs)
        )
    _, cs = w.wall.trig(angle)
    sn, cn = w.wall.trig(Iv(rr) * cs * side)
    plane = Cx(cn, sn)
    # The incident wave has zero second y derivative.
    raw = [plane, plane * 0, plane.timesi() * side]
    vals = []
    errs = []
    ep = radial_error + angular_error * (
        Iv(rr[:, -1:]) + (Iv(rr[:, -1:]) * angle).sqr()
    )
    for j, v in enumerate(raw):
        z, e = ball(v)
        vals.append(z)
        errs.append(
            (Iv(e) + (ep if j != 1 else Iv(0)) + (const(TILT).sqr() if j else Iv(0))).hi
        )
    sets.extend((np.stack(vals, axis=2)[rev], np.stack(errs, axis=2)[rev]))
    anchors = [F(i, 32) for i in range(80, 241)]
    used, inv = np.unique(
        np.searchsorted([float(x) for x in anchors], lo, side="right") - 1,
        return_inverse=True,
    )
    tails = [w.jets.tail_table(RADIUS, anchors[i]) for i in used]
    # Global symbol bounds in both angular components from the wall-jet lemma.
    e2 = [
        w.wall.choice([t[2, 2 * d] for t in tails], inv).sqrt() * growth
        for d, growth in zip((0, 2, 1), (1, 4, 2))
    ]
    return *sets, np.stack([e.hi[rev] for e in e2], axis=1)


def prepare(left, right, nr, nt):
    q, mu, ell = weights()
    left = data(left, nr, nt, -1)
    right = data(right, nr, nt, 1)
    cc = np.concatenate([s[0].mean(axis=1) for s in (left, right)], axis=1)
    pp = np.concatenate([s[4].mean(axis=1) for s in (left, right)], axis=1)
    # The polar rectangles straddle the incidence axis, so the midpoint sine
    # symbols are zero. This choice only selects subsequent dual weights.
    m = pp[:, None, :] + np.einsum("bjn,ln->blj", cc, w.jets.midpoint(mu))
    G = np.einsum("bjn,ln,bkn->bljk", cc, q.mid(), cc.conj())
    return m, G, ell, left, right, q.hi


def dual(pre, idx, a, b):
    m, g = pre[:2]
    T = np.zeros((len(idx), 1, 4, 6))
    T[:, 0, 0, 0] = T[:, 0, 2, 3] = 1
    T[:, 0, 1, 1] = 1 - a
    T[:, 0, 1, 2] = -a
    T[:, 0, 3, 4] = 1 - b
    T[:, 0, 3, 5] = -b
    z = T @ m[idx, :, :, None]
    cov = T @ g[idx] @ T.swapaxes(-1, -2)
    norm = np.max(abs(cov), axis=(-2, -1), keepdims=True)
    scores = []
    choices = []
    for ridge in (1e-14, 0.003, 0.015):
        v = np.linalg.solve(cov + np.eye(4) * norm * ridge, z)[:, :, :, 0]
        flat = np.repeat(idx, len(LAMS))
        rows = np.tile(np.arange(len(LAMS)), len(idx))
        score = rank_margin(
            pre,
            flat,
            rows,
            v.reshape(-1, 4),
            np.repeat(a, len(LAMS)),
            np.repeat(b, len(LAMS)),
        ).reshape(len(idx), len(LAMS))
        scores.append(score)
        choices.append(v)
    best = np.stack(scores, axis=1).reshape(len(idx), -1).argmax(axis=1)
    choose, row = np.divmod(best, len(LAMS))
    return row, np.stack(choices, axis=1)[np.arange(len(idx)), choose, row]


def rank_margin(pre, idx, row, v, a, b):
    """Approximate lower bound used only to rank candidate multipliers."""
    _, _, _, left, right, q = pre
    z = np.stack(
        (
            v[:, 0],
            v[:, 1] * (1 - a),
            -v[:, 1] * a,
            v[:, 2],
            v[:, 3] * (1 - b),
            -v[:, 3] * b,
        ),
        axis=1,
    )
    size = np.abs(z) * (1 + ROUND) + 1e-280
    lam = np.asarray(LAMS)[row, None]
    ell = (lam - 1j) * 0.5 * (-1j) ** np.arange(N + 1)
    t00 = w.jets.tail_table(RADIUS, F(5, 2))[0, 0].sqrt().hi
    tail = (lam[:, 0] + 1) * 0.5 * t00
    sets = []
    for k, side in enumerate((left, right)):
        C, ec, S, es, p, ep, tails = side
        mag = size[:, 3 * k : 3 * k + 3]
        co = z[:, 3 * k : 3 * k + 3].conj()
        tail += np.sum(mag * tails[idx], axis=1)

        def read(values, co=co):
            return np.einsum("bi,bcin->bcn", co, values[idx])

        def error(values, errors, mag=mag):
            return (
                np.einsum(
                    "bi,bcin->bcn", mag, errors[idx] + ROUND * np.abs(values[idx])
                )
                * (1 + ROUND)
                + 1e-275
            )

        f = read(C)
        g = read(S)
        df = error(C, ec)
        dg = error(S, es)
        # A simultaneous reflection flips the complete sine reading, allowing
        # the triangle bound only after its three symbols have been combined.
        zg = np.abs(g) + dg + ROUND * np.abs(g)
        ip = 2 * np.einsum("bi,bci->bc", co, p[idx]).real
        ip -= (
            2
            * np.einsum("bi,bci->bc", mag, ep[idx] + ROUND * np.abs(p[idx]))
            * (1 + ROUND)
        )
        sets.append((f, df, zg, ip))
    f, df, g, ip = sets[0]
    h, dh, jp, iq = sets[1]
    margin = np.full(len(idx), np.inf)
    for l, r in ((0, 0), (0, 1), (1, 0), (1, 1)):
        central = ell + f[:, l] + h[:, r]
        err = df[:, l] + dh[:, r] + ROUND * (abs(ell) + abs(f[:, l]) + abs(h[:, r]) + 1)
        cost = np.sum(
            q[row] * ((abs(central) + err) ** 2 + (g[:, l] + jp[:, r]) ** 2), axis=1
        )
        bound = cost + tail * tail
        val = ip[:, l] + iq[:, r]
        margin = np.minimum(
            margin, val - bound - (abs(ip[:, l]) + abs(iq[:, r]) + bound + 1) * ROUND
        )
    return margin


def endpoint(pre, idx, row, v, a, b):
    """Outward arithmetic for a common witness at one curvature corner."""
    _, _, ell, left, right, q = pre
    z = conj(w.boxed(v))
    tail = (
        (Iv(np.asarray(LAMS)[row]) + 1)
        * 0.5
        * w.jets.tail_table(RADIUS, F(5, 2))[0, 0].sqrt()
    )
    readings = []
    for side, curvature, first in ((left, a, 0), (right, b, 2)):
        C, ec, S, es, p, ep, tails = side
        co = (
            z[:, first],
            z[:, first + 1] * (1 - Iv(curvature)),
            z[:, first + 1] * (-Iv(curvature)),
        )
        fc, fs = Cx(Iv(0)), Cx(Iv(0))
        dc, ds, ip = Iv(0), Iv(0), Iv(0)
        for j, multiplier in enumerate(co):
            size = Iv(multiplier.absup())
            tail = tail + size * Iv(tails[idx, j])
            ip = (
                ip
                + (multiplier[:, None] * w.boxed(p[idx, :, j])).re
                - size[:, None] * Iv(ep[idx, :, j])
            )
            fc = fc + multiplier[:, None, None] * w.boxed(C[idx, :, j])
            fs = fs + multiplier[:, None, None] * w.boxed(S[idx, :, j])
            dc = dc + size[:, None, None] * Iv(ec[idx, :, j])
            ds = ds + size[:, None, None] * Iv(es[idx, :, j])
        readings.append((fc, dc, Iv(fs.absup()) + ds, ip * 2))
    f, df, g, ip = readings[0]
    h, dh, jg, iq = readings[1]
    good = np.ones(len(idx), dtype=bool)
    for l, r in ((0, 0), (0, 1), (1, 0), (1, 1)):
        ca = Iv((ell[row] + f[:, l] + h[:, r]).absup()) + df[:, l] + dh[:, r]
        cost = isum(Iv(q[row]) * (ca.sqr() + (g[:, l] + jg[:, r]).sqr()))
        good &= (ip[:, l] + iq[:, r] - cost - tail.sqr()).lo > 0
    return good


def all_curves(pre):
    # Independent dyadic curvature intervals. A common witness at the four
    # corners works throughout the box, by concavity for fixed weights.
    n = len(pre[0])
    passed = np.ones(n, bool)
    idx = np.arange(n)
    a = np.zeros(n)
    b = np.zeros(n)
    ha = hb = 1.0
    for depth in range(17):
        if not len(idx):
            break
        keep = []
        for sl in range(0, len(idx), 48):
            ix = idx[sl : sl + 48]
            x = a[sl : sl + 48]
            y = b[sl : sl + 48]
            row, v = dual(pre, ix, x + ha / 2, y + hb / 2)
            good = np.ones(len(ix), bool)
            for i, j in ((0, 0), (0, 1), (1, 0), (1, 1)):
                good &= endpoint(pre, ix, row, v, x + i * ha, y + j * hb)
            bad = np.flatnonzero(~good)
            if len(bad):
                xp, yp = x[bad] + ha / 2, y[bad] + hb / 2
                mid = (
                    (rank_margin(pre, ix[bad], row[bad], v[bad], xp, yp) > 0)
                    if depth < 16
                    else np.zeros(len(bad), bool)
                )
                keep.extend(sl + bad[mid])
                passed[ix[bad[~mid]]] = False
        k = np.asarray(keep, dtype=int)
        k = k[passed[idx[k]]]
        idx = np.repeat(idx[k], 2)
        a = np.repeat(a[k], 2)
        b = np.repeat(b[k], 2)
        if depth % 2 == 0:
            ha /= 2
            a[1::2] += ha
        else:
            hb /= 2
            b[1::2] += hb
    return passed


def certify(nt=512, y=F(1, 32), limit=10):
    rad = F(59, 2)
    nr = 128
    alpha = w.wall.PI * const(F(2, nt))
    sn, _ = w.wall.trig(alpha)
    assert nt >= 8 and (const(WIDTH - RIGHT) * sn).lo > const(y).hi
    # For each x bound, use r <= sqrt(x^2+y^2) < x + y^2/(2x).
    rL = LEFT + y * y / (2 * LEFT)
    rR = RIGHT + y * y / (2 * RIGHT)

    def ids(lo, hi):
        return np.arange(
            max(0, int((lo - F(5, 2)) * nr / rad) - 1),
            int((hi - F(5, 2)) * nr / rad) + 1,
        )

    l, r = np.meshgrid(ids(WIDTH - RIGHT, rL), ids(WIDTH - LEFT, rR), indexing="ij")
    l, r = l.ravel(), r.ravel()
    for level in range(limit + 1):
        lo = 2.5 + 29.5 * l / nr
        ro = 2.5 + 29.5 * r / nr
        step = 29.5 / nr
        mask = (
            (lo <= const(rL).hi)
            & (ro <= const(rR).hi)
            & (lo + ro + 2 * step >= float(WIDTH))
        )
        l, r = l[mask], r[mask]
        opened = []
        for start in range(0, len(l), 128):
            sl = slice(start, start + 128)
            fail = np.flatnonzero(~all_curves(prepare(l[sl], r[sl], nr, nt)))
            opened.extend(start + fail)
        print(
            f"Radial level {level}, {len(l)} products, {len(opened)} open.", flush=True
        )
        if not opened:
            return
        if len(opened) > 100000:
            raise ValueError("too many unresolved products")
        l = 2 * np.repeat(l[opened], 4) + np.tile([0, 0, 1, 1], len(opened))
        r = 2 * np.repeat(r[opened], 4) + np.tile([0, 1, 0, 1], len(opened))
        nr *= 2
    raise ValueError("unresolved contact pairs")


def equal_heights():
    # The left support of the 2.36 polygon is 231/32. Equal opposite
    # abscissas imply radii within y^2/(2h) of their common height h.
    lo, hi, y = F(39, 8), F(231, 32), F(3, 50)
    nr, nt = 1024, 512
    delta = y * y / (2 * lo)
    step = F(59, 2 * nr)
    start = F(5, 2)
    sn, _ = w.wall.trig(w.wall.PI * const(F(2, nt)))
    assert (const(lo) * sn).lo > const(F(59, 1000)).hi
    assert (const(5) * sn).lo > const(y).hi and delta < step
    idx = np.arange(int((lo - start) // step), int((hi + delta - start) // step) + 1)
    l = np.repeat(idx, 3)
    r = l + np.tile([-1, 0, 1], len(idx))
    for level in range(8):
        rl = 2.5 + float(step) * l
        rr = 2.5 + float(step) * r
        mask = (
            (rl <= const(hi + delta).hi)
            & (rr <= const(hi + delta).hi)
            & (rl + float(step) >= float(lo))
            & (rr + float(step) >= float(lo))
            & (abs(rl - rr) <= const(step + delta).hi)
        )
        l, r = l[mask], r[mask]
        good = np.concatenate(
            [
                all_curves(prepare(l[k : k + 128], r[k : k + 128], nr, nt))
                for k in range(0, len(l), 128)
            ]
        )
        print(
            f"Equal-height level {level}, {len(l)} products, {sum(~good)} open.",
            flush=True,
        )
        if np.all(good):
            return
        l = 2 * np.repeat(l[~good], 4) + np.tile([0, 0, 1, 1], sum(~good))
        r = 2 * np.repeat(r[~good], 4) + np.tile([0, 1, 0, 1], sum(~good))
        nr *= 2
        step /= 2
    raise ValueError("unresolved equal heights")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--nt", type=int, default=512)
    parser.add_argument("--y", type=F, default=F(1, 32))
    parser.add_argument("--order", type=int)
    parser.add_argument("--equal", action="store_true")
    parser.add_argument("--tilt", type=F, default=F(0))
    args = parser.parse_args()
    TILT = args.tilt
    assert 0 <= TILT <= 1
    if args.order is None:
        args.order = 24 if args.equal else 36
    assert 18 <= args.order <= 64
    w.wall.ORDER = N = args.order
    w.wall.verify_constants()
    if args.equal:
        RADIUS = F(59, 25)
        LAMS = [24, 32, 48, 64, 96, 128]
        equal_heights()
    else:
        certify(args.nt, args.y)
