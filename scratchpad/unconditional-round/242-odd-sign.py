"""Enclose wall jets under the sign of a single measured odd Fourier functional."""

import json
import sys
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
source = import_module("237-native-radius")
forms = import_module("230-projective-monopole")
roof, engine = source.roof, source.engine
jet = roof.jet
Iv, Cx = jet.Iv, jet.Cx
A = F(223, 100)
OFFSET = F(1, 16)
ODD = (
    np.array(
        [
            -1570,
            3585,
            667,
            -5400,
            82654,
            134983,
            -142212,
            82771,
            62638,
            -3244,
            -250265,
            -272209,
            349877,
            -3184136,
        ]
    ).reshape(7, 2)
    / 2**16
)
RAW = [
    (32 * l, e, 16 * k)
    for l in (4, 5, 6, 8, 12)
    for e in (51, 90, 128, 166)
    for k in (4, 6, 8, 10, 12)
]


def configure():
    source.configure(A, True, None)
    forms.w = jet.w
    source.region(True)
    rows = roof.expanded_rows()
    assert len(engine.CUTS) == 102
    assert (engine.CUTS[0], engine.CUTS[-1]) == (-rows[0][2], rows[14][2])


@lru_cache(maxsize=32)
def bank_for(i):
    w = jet.w
    phase0 = roof.lib.BASE_BANK(A, float(-engine.panel(i)[2]), 1)
    rows = json.loads(Path(__file__).with_name("242-odd-rows.json").read_text())[str(i)]
    bank = roof.lib.augment(A, tuple(a[:0] for a in phase0), [RAW[n] for n in rows])
    ph, _, _, t, h, g = bank[:6]
    t, h, g = t[:, :7], h[:, :7], g[:, :7]
    ell = w.boxed(ODD[:, 0] - 1j * ODD[:, 1]) * ph[:, None]
    x, y = ell.re, -ell.im
    z = h.sqr()
    u, v = t.sqr() + z * g.sqr(), z * g
    xx, yy = u * x + v * y, v * x + z * y
    vector = ph[:, None] * Cx(xx, yy)
    variance = w.signed_sum(x * xx + y * yy)
    return bank, vector, variance


def preparation(bank, vector, data):
    gram, Z, H = jet.prepare(bank, data)
    R, B = data[:2]
    cn, sn = data[-1][2:4]
    phase = jet.mid(vector)
    shifts = np.stack(
        [
            (
                jet.mid(r)[:, 1:8] * sn.mid()[:, 1:8]
                + jet.mid(b)[:, 1:8] * cn.mid()[:, 1:8]
            )
            @ phase.T
            for r, b in zip(R, B)
        ],
        axis=-1,
    )
    shift = np.stack([shifts.real, shifts.imag], axis=-1).reshape(*shifts.shape[:2], 8)
    return gram, Z, H, shift


def witness(pre, variance, idx, rho, rank):
    gram, Z, H, shift = pre
    K = len(idx)
    T = np.zeros((K, 6, 8))
    T[:, :4, :4] = np.eye(4)
    T[:, 4, 4] = T[:, 5, 5] = 1 - rho
    T[:, 4, 6] = T[:, 5, 7] = -rho
    T = T[:, None, :, :]
    D = T @ Z[idx]
    l = T @ shift[idx, :, :, None]
    G = T @ gram[idx] @ T.swapaxes(-1, -2)
    ii = np.arange(6)
    G[:, :, ii, ii] += 1e-13 * np.maximum(
        G[:, :, ii, ii].max(axis=2, keepdims=True), 1e-100
    )
    sol = np.linalg.solve(G, np.concatenate([D, l], axis=-1))
    co, ql = sol[:, :, :, :3], sol[:, :, :, 3:]
    residual = H[None] + D.swapaxes(-1, -2) @ co
    cross = -(l.swapaxes(-1, -2) @ co)[:, :, 0, :]
    var = variance.mid()[None, :] - (l.swapaxes(-1, -2) @ ql)[:, :, 0, 0]
    block = residual[:, :, 1:, 1:]
    good = np.linalg.eigvalsh(block)[:, :, 0] > 1e-9
    B = block.copy()
    B[~good] = np.eye(2)
    mstar = np.linalg.solve(B, -residual[:, :, 1:, 0:1])[:, :, :, 0]
    left = np.linalg.solve(B, cross[:, :, 1:, None])[:, :, :, 0]
    mu = cross[:, :, 0] + (cross[:, :, 1:] * mstar).sum(2)
    var = var + (cross[:, :, 1:] * left).sum(2)
    tau = np.where(
        good & (var > 1e-10), 2 * np.maximum(mu, 0) / np.maximum(var, 1e-10), 0
    )
    co[:, :, :, 0] -= tau[:, :, None] * ql[:, :, :, 0] * 0.5
    D[:, :, :, 0] -= tau[:, :, None] * l[:, :, :, 0] * 0.5
    residual = H[None] + D.swapaxes(-1, -2) @ co
    residual[:, :, 0, 0] -= tau * tau * variance.mid()[None, :] / 4
    score = np.linalg.eigvalsh(residual)[:, :, 0]
    row = np.argsort(score, axis=1)[:, -1 - rank]
    ix = np.arange(K)
    c = co[ix, row, ::2, :] - 1j * co[ix, row, 1::2, :]
    h = residual[ix, row]
    center = np.zeros((K, 2))
    ok = score[ix, row] > 0
    center[ok] = np.linalg.solve(h[ok, 1:, 1:], -h[ok, 1:, 0:1])[:, :, 0]
    c[:, :, 0] += np.einsum("bij,bj->bi", c[:, :, 1:], center)
    return row, c, center, tau[ix, row]


def finite_sines(data):
    base, delta, cn, sn, b, e, r, *_ = data[-1]
    h = base[:, 1:8]
    hp = delta[:, 1:8] + h.timesi()
    rn = (1 / r[:, None]) * np.arange(1, 8)
    b, e, r = b[:, None], e[:, None], r[:, None]
    cs, st = cn[:, 1:8], sn[:, 1:8]
    dif = b.sqr() - e.sqr()
    return [
        h * st,
        hp * b * st + h * e * rn * cs,
        (h * (dif * rn.sqr() - b.sqr()) - hp * dif / r) * st
        + (hp - h / r) * (2 * b * e * rn) * cs,
        hp * (-e) * st + h * b * rn * cs,
    ]


def endpoint(
    bank, vector, variance, data, tails, sines, normals, idx, row, co, center, tau, rho
):
    w = jet.w
    raw = (*data[-1][:-2], normals[idx], 1)
    a, b, c, d, e, f = forms.form(
        bank,
        (*data[:-1], raw),
        tails,
        idx,
        row,
        co,
        Cx(Iv(center[:, 0]), Iv(center[:, 1])),
        rho,
    )

    # Read the known seven sine coefficients against the very same wall jets.
    # These coefficients vanish identically in all higher orders.
    def summ(z):
        return Cx(w.signed_sum(z.re), w.signed_sum(z.im))

    U = [summ(t[idx] * vector[row]) for t in sines]
    u = [U[0], U[1], U[2] * (1 - Iv(rho)) - U[3] * Iv(rho)]
    fix = []
    for k in range(3):
        fix.append(sum(((w.boxed(co[:, j, k]) * u[j]).re for j in range(3)), Iv(0)))
    strength = Iv(tau)
    assert np.all(tau >= 0)
    a = a - strength * fix[0] - strength.sqr() * variance[row] * 0.25
    b = b - strength * fix[1] * 0.5
    c = c - strength * fix[2] * 0.5
    df = d * f - e.sqr()
    det = a * df - b.sqr() * f - c.sqr() * d + 2 * b * c * e
    return (d.lo > 0) & (df.lo > 0) & (det.lo > 0)


def conditional(i, ri, ti, nr, nt):
    bank, vector, var = bank_for(i)
    data, normals = engine.data_at(i, ri, ti, nr, nt, True)
    tail = engine.tails(jet.w, ri, nr, True)
    pre = preparation(bank, vector, data)
    sines = finite_sines(data)
    start = engine.panel(i)[-1]
    idx = np.arange(len(ri))
    lo = np.full(len(idx), start)
    hi = np.ones(len(idx))
    passed = np.ones(len(idx), bool)
    for depth in range(12):
        if not len(idx):
            break
        divide = []
        for j in range(0, len(idx), 128):
            ii = idx[j : j + 128]
            low = lo[j : j + 128]
            high = hi[j : j + 128]
            mid = (low + high) * 0.5
            remaining = np.arange(len(ii))
            for rank in range(3 if nr >= 64 << 7 else 1):
                if not len(remaining):
                    break
                ix = ii[remaining]
                row, co, cen, tau = witness(pre, var, ix, mid[remaining], rank)

                def check(
                    v, sel, ix=ix, row=row, co=co, cen=cen, tau=tau, remaining=remaining
                ):
                    return endpoint(
                        bank,
                        vector,
                        var,
                        data,
                        tail,
                        sines,
                        normals,
                        ix[sel],
                        row[sel],
                        co[sel],
                        cen[sel],
                        tau[sel],
                        v[remaining[sel]],
                    )

                allix = np.arange(len(ix))
                ok = check(low, allix) & check(high, allix)
                bad = np.flatnonzero(~ok)
                if depth < 11 and len(bad):
                    midok = check(mid, bad)
                    divide.extend(j + remaining[bad[midok]])
                    bad = bad[~midok]
                remaining = remaining[bad]
            passed[ii[remaining]] = False
        z = np.array(divide, int)
        z = z[passed[idx[z]]]
        mid = (lo[z] + hi[z]) * 0.5
        idx = np.repeat(idx[z], 2)
        lo = np.column_stack([lo[z], mid]).ravel()
        hi = np.column_stack([mid, hi[z]]).ravel()
    return passed


def lowered(x):
    y, s, c = source.graph(x)
    return y - OFFSET, s, c


def fringe(i, ri, ti, nr, nt):
    x, valid = roof.BASE_ABSCISSA(i, ri, ti, nr, nt)
    mid, low, slope, curve, *_ = engine.panel(i)
    dx = x - jet.const(mid)
    ceiling = (
        jet.const(low + 2 * OFFSET)
        + jet.const(slope) * dx
        + jet.const(curve / 2) * dx.sqr()
    )
    y = engine.ORDINARY.wall.geometry(ri, ti, nr, nt, 0, 1)
    return x, valid & (y.lo <= ceiling.hi)


def piece(i, j, parts):
    configure()
    engine.graph = lowered
    engine.abscissa = fringe
    engine.conditional_pass = conditional
    engine.GUARDS = engine.RIGHT_GUARDS = ()
    a, b = engine.CUTS[i : i + 2]
    engine.CUTS[i : i + 2] = [a + (b - a) * h / parts for h in (j, j + 1)]
    engine.panel.cache_clear()
    engine.certify_panel(i)


def run(job):
    i, j, size = job
    piece(i, j, size)
    print(f"Verified odd sign on panel {i} part {j}/{size}.", flush=True)


def pieces():
    for i in range(101):
        parts = 4
        for j in range(parts):
            yield i, j, parts


if __name__ == "__main__":
    from argparse import ArgumentParser
    from concurrent.futures import ProcessPoolExecutor

    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--piece", nargs=3, type=int, metavar=("PANEL", "PART", "COUNT")
    )
    parser.add_argument("--workers", type=int, default=1)
    opts = parser.parse_args()
    if opts.piece is not None:
        i, j, size = opts.piece
        assert 0 <= i < 101 and 0 <= j < size
        run(opts.piece)
    else:
        assert opts.workers >= 1
        with ProcessPoolExecutor(opts.workers) as pool:
            for _ in pool.map(run, pieces()):
                pass
        print("All 101 panels of the signed upper contact strip verified.")
