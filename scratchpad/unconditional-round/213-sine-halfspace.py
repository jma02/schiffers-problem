"""Certify opposite-signed first sine coefficients at selected 2.21 wall contacts."""

import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
polygon = import_module("204-face-cones")
w = polygon.walls
Iv, Cx, const = w.Iv, w.Cx, w.const
mid, conj = w.jets.midpoint, w.jets.conj
A = F(221, 100)
N = w.wall.ORDER
FACES = {
    4: F(11, 8),
    5: F(-7, 16),
    8: F(37, 16),
    16: F(1),
    18: F(13, 8),
}
LAMS = [3.5, 4, 4.5, 5, 5.5, 6, 8, 10, 14, 22, 32, 40]
GAMMAS = [0, 2, 3.5, 4.5, 5, 5.5, 8, 14, 24, 34]


@lru_cache(maxsize=1)
def bank():
    rows = w.trace.bessel_rows(A, N)
    assert all(j[0] > 0 for j, _ in rows)
    assert rows[-1][1][1] < rows[-2][1][0] < 0
    s = w.pack(
        [
            Iv(const(y[0]).lo, const(y[1]).hi) / Iv(const(j[0]).lo, const(j[1]).hi)
            for j, y in rows
        ]
    )
    lam, gamma = np.array([(l, g) for l in LAMS for g in GAMMAS]).T
    t = Iv(lam[:, None]) - s
    assert np.all(t[:, 1:].lo > 0)
    q = 2 / t[:, 1:]
    ell = Cx(Iv(lam[:, None]), Iv(-np.ones((len(lam), 1)))) * 0.5
    ell = ell * w.boxed((-1j) ** np.arange(N + 1))
    sine = np.zeros((len(lam), N), complex)
    sine[:, 0] = -0.5j * gamma
    return lam, t[:, 0], q, ell, w.boxed(sine)


def symbols(ri, ti, nr, nt, nx, ny):
    R, B, C, p, growth, raw = w.symbols(ri, ti, nr, nt, nx, ny)
    cn, sn = raw[2:4]
    S = [r * sn + b * cn for r, b in zip(R, B)]
    return C, S, p, growth


def choose(data, rho):
    C, S, p, _ = data
    _, t0, q, ell, sine = bank()

    def rows(xs):
        a, b, h, v = map(mid, xs)
        y = rho[:, None] if h.ndim == 2 else rho
        return np.stack([a, b, (1 - y) * h - y * v], axis=1)

    c, s, p = map(rows, (C, S, p))
    q = q.mid()
    l, d = mid(ell), mid(sine)
    mu_c, mu_s = -q * l[:, 1:].conj(), -q * d.conj()
    z0 = (
        p[:, None, :]
        + np.einsum("bjn,ln->blj", c[:, :, 1:], mu_c)
        + np.einsum("bjn,ln->blj", s[:, :, 1:], mu_s)
    )
    z1 = np.broadcast_to(c[:, None, :, 0], z0.shape)
    z = np.stack([z0, z1], axis=-1)
    g = sum(
        np.einsum("bjn,ln,bkn->bljk", a[:, :, 1:], q, a[:, :, 1:].conj())
        for a in (c, s)
    )
    v = np.linalg.solve(g, z)
    form = z.conj().swapaxes(-1, -2) @ v
    form[:, :, 0, 0] -= np.sum(q * (abs(l[:, 1:]) ** 2 + abs(d) ** 2), axis=1)
    form[:, :, 0, 1] += l[:, 0]
    form[:, :, 1, 0] += l[:, 0].conj()
    form[:, :, 1, 1] += t0.mid()
    score = np.linalg.eigvalsh(form)[..., 0]
    i = np.argmax(score, axis=1)
    return i, v[np.arange(len(i)), i].conj()


def endpoint(data, tails, rho, idx, coef):
    C, S, p, growth = data
    lam, t0, q, ell, sine = bank()
    p0, cs, ss, cost_bound = [], [], [], []
    for j in range(2):
        l, z, y = [w.boxed(a) for a in coef[:, :, j].T]
        weights = [l, z, y * (1 - Iv(rho)), y * (-Iv(rho))]
        p0.append(sum((a * b for a, b in zip(weights, p)), Cx(Iv(0))))

        def reading(symbol, weights):
            return sum((a[:, None] * b for a, b in zip(weights, symbol)), Cx(Iv(0)))

        cs.append(reading(C, weights))
        ss.append(reading(S, weights))
        g = sum((Iv(a.absup()) * b for a, b in zip(weights, growth)), Iv(0))
        value = g.sqr() * tails[2, 4]
        if j == 0:
            half = (Iv(lam[idx]) + 1) * 0.5
            value += 2 * half * g * tails[1, 2] + half.sqr() * tails[0, 0]
        cost_bound.append(2 * value)
    aa = [cs[0][:, 1:] + ell[idx, 1:], cs[1][:, 1:]]
    bb = [ss[0][:, 1:] + sine[idx], ss[1][:, 1:]]

    # Lower Hermitian form on homogeneous coordinates (1,b_0).
    def diagonal(j, raw):
        return (
            raw - w.signed_sum(q[idx] * (aa[j].abs2() + bb[j].abs2())) - cost_bound[j]
        )

    a = diagonal(0, 2 * p0[0].re)
    d = diagonal(1, t0[idx] + 2 * cs[1][:, 0].re)
    m = ell[idx, 0] + cs[0][:, 0] + conj(p0[1])
    cross = (aa[0] * conj(aa[1]) + bb[0] * conj(bb[1])) * q[idx]
    off = m - Cx(w.signed_sum(cross.re), w.signed_sum(cross.im))
    return (d.lo > 0) & ((a * d - off.abs2()).lo > 0)


def test(ri, ti, nr, nt, nx, ny):
    data = symbols(ri, ti, nr, nt, nx, ny)
    anchors = tuple(F(s, 32) for s in range(96, 193))
    low = 2.5 + 29.5 * ri / nr
    assert min(low) >= 3
    selected = np.searchsorted([float(r) for r in anchors], low, side="right") - 1
    used, key = np.unique(selected, return_inverse=True)
    tails = {
        k: w.wall.choice([w.jets.tail_table(A, anchors[i])[k] for i in used], key)
        for k in ((2, 4), (1, 2), (0, 0))
    }

    def try_interval(indices, lo, hi, depth):
        if not len(indices):
            return indices
        subset = tuple(
            [[z[indices] for z in values] for values in data[:3]] + [data[3]]
        )
        subtail = {k: v[indices] for k, v in tails.items()}
        middle = (lo + hi) / 2
        idx, co = choose(subset, np.full(len(indices), middle))

        def passed(r):
            return endpoint(subset, subtail, np.full(len(indices), r), idx, co)

        good = passed(lo) & passed(hi)
        if good.all() or depth == 8:
            return indices[~good]
        on_mid = passed(middle)
        keep = indices[~good & on_mid]
        fail = indices[~good & ~on_mid]
        left = try_interval(keep, lo, middle, depth + 1)
        right = try_interval(np.setdiff1d(keep, left), middle, hi, depth + 1)
        return np.concatenate([fail, left, right])

    return try_interval(np.arange(len(ri)), 0.0, 1.0, 0)


def check_face(i):
    nx, ny, c = polygon.TRIM if i == 18 else polygon.FACETS[i]
    x = FACES[i]
    y = (c - nx * x) / ny
    nr, nt = 1 << 14, 1 << 15
    ri = int((np.hypot(float(x), float(y)) - 2.5) * nr / 29.5)
    ti = int((np.arctan2(float(y), float(x)) / np.pi + 1) * nt / 2)
    lo = F(5, 2) + F(59, 2) * F(ri - 1, nr)
    hi = F(5, 2) + F(59, 2) * F(ri + 2, nr)
    assert lo**2 < x * x + y * y < hi**2
    for j, left in [(ti - 1, True), (ti + 2, False)]:
        sn, cs = w.wall.trig(w.wall.PI * const(F(2 * j, nt) - 1))
        dot = cs * const(x) + sn * const(y)
        cross = cs * const(y) - sn * const(x)
        assert dot.lo > 0 and (cross.lo > 0 if left else cross.hi < 0)
    rr, tt = np.meshgrid(range(ri - 1, ri + 2), range(ti - 1, ti + 2), indexing="ij")
    rr, tt = rr.ravel(), tt.ravel()
    for depth in range(7):
        failed = test(rr, tt, nr, nt, float(nx), float(ny))
        if not len(failed):
            print(
                f"Face {i}, ({x}, {y}): 9 polar cells and all curvatures closed "
                f"at depth {depth}; upper contact needs Im b_(1,s) > 0.",
                flush=True,
            )
            return
        if len(failed) > 1000:
            raise ValueError(f"face {i} unresolved at depth {depth}")
        rr = 2 * np.repeat(rr[failed], 4) + np.tile([0, 0, 1, 1], len(failed))
        tt = 2 * np.repeat(tt[failed], 4) + np.tile([0, 1, 0, 1], len(failed))
        nr *= 2
        nt *= 2
    raise ValueError(f"face {i} unresolved")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--face", type=int, choices=list(FACES))
    args = parser.parse_args()
    w.wall.verify_constants()
    for face in FACES if args.face is None else [args.face]:
        check_face(face)
