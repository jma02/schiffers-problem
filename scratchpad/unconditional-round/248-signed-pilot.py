"""Probe the seven fixed sine harmonics at selected contacts above radius 2.23."""

import math
import sys
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sign = import_module("242-odd-sign")
q = sign.engine
SITES = (
    (20, F(-5, 2)),
    (21, F(-5, 2)),
    (44, F(-1, 8)),
    (45, F(-1, 8)),
    (70, F(141, 64)),
    (76, F(23, 8)),
    (77, F(23, 8)),
    (81, F(17, 5)),
    (98, F(179, 32)),
    (100, F(46735, 8192)),
)
FRACTIONS = (0, 0.025, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.45, 0.65, 0.85, 1)


def scores(pre, variance, start):
    gram, drive, energy, shift = pre
    samples = []
    for fraction in FRACTIONS:
        rho = start + (1 - start) * fraction
        transfer = np.zeros((6, 8))
        transfer[:4, :4] = np.eye(4)
        transfer[4:, 4:6] = np.eye(2) * (1 - rho)
        transfer[4:, 6:8] = -np.eye(2) * rho
        G = transfer @ gram[0] @ transfer.T
        D = transfer @ drive[0]
        d = (transfer @ shift[0, :, :, None])[:, :, 0]
        gx = np.linalg.solve(G, D)
        gd = np.linalg.solve(G, d[:, :, None])[:, :, 0]
        H = energy + D.swapaxes(1, 2) @ gx
        J = -(d[:, None, :] @ gx)[:, 0, :]
        V = variance.mid() - (gd * d).sum(axis=1)
        good = np.linalg.eigvalsh(H[:, 1:, 1:])[:, 0] > 1e-10
        H, J, V = H[good], J[good], V[good]
        B = H[:, 1:, 1:]
        m = np.linalg.solve(B, -H[:, 1:, 0:1])[:, :, 0]
        left = np.linalg.solve(B, J[:, 1:, None])[:, :, 0]
        V += (left * J[:, 1:]).sum(axis=1)
        mu = J[:, 0] + (J[:, 1:] * m).sum(axis=1)
        residual = (
            H[:, 0, 0] + (H[:, 0, 1:] * m).sum(axis=1) + np.maximum(mu, 0) ** 2 / V
        )
        assert np.all(V > 0)
        row = np.full(len(good), -np.inf)
        row[good] = residual
        samples.append(row)
    return np.asarray(samples)


def extra_bank(raw):
    w = sign.jet.w
    original = sign.roof.lib.BASE_BANK(sign.A, 0, 1)
    bank = sign.roof.lib.augment(sign.A, tuple(v[:0] for v in original), raw)
    ph, _, _, t, h, g = bank[:6]
    t, h, g = t[:, :7], h[:, :7], g[:, :7]
    ell = w.boxed(sign.ODD[:, 0] - 1j * sign.ODD[:, 1]) * ph[:, None]
    x, y = ell.re, -ell.im
    u, v, z = t.sqr() + (h * g).sqr(), h.sqr() * g, h.sqr()
    xp, yp = u * x + v * y, v * x + z * y
    return bank, ph[:, None] * sign.Cx(xp, yp), w.signed_sum(x * xp + y * yp)


def refine(i, x, data, ri, ti, nr, nt):
    raw = [
        (l, e, k)
        for l in range(96, 385, 16)
        for e in range(32, 201, 12)
        for k in range(74, 211, 8)
    ]
    parts = []
    for start in range(0, len(raw), 250):
        bank, vec, var = extra_bank(raw[start : start + 250])
        pre = sign.preparation(bank, vec, data)
        parts.append(scores(pre, var, q.panel(i)[-1]))
    all_scores = np.concatenate(parts, axis=1)
    ids = np.unique(np.argsort(all_scores, axis=1)[:, -3:])
    best = extra_bank([raw[j] for j in ids])
    old = sign.bank_for
    sign.bank_for = lambda _: best
    try:
        ok = sign.conditional(i, ri, ti, nr, nt)[0]
    finally:
        sign.bank_for = old
    by_curv = all_scores.max(axis=1)
    j = np.argmin(by_curv)
    print(
        "refined",
        x,
        len(raw),
        raw[np.argmax(all_scores[j])],
        by_curv[j],
        FRACTIONS[j],
        int(ok),
        sep="\t",
        flush=True,
    )


def check(a):
    sign.A = a
    sign.configure()
    sign.bank_for.cache_clear()
    q.graph = sign.lowered
    q.abscissa = sign.roof.BASE_ABSCISSA
    cuts = list(q.CUTS)
    nr = 2**20
    nt = 2 * nr
    for i, x in SITES:
        lo, hi = cuts[i : i + 2]
        assert lo <= x <= hi
        q.CUTS = list(cuts)
        q.CUTS[i : i + 2] = [max(lo, x - F(1, 2**14)), min(hi, x + F(1, 2**14))]
        q.panel.cache_clear()
        y = sign.lowered(x)[0]
        ri = np.array([int((math.hypot(float(x), float(y)) - 2.5) * nr / 29.5)])
        ti = np.array([int((math.atan2(float(y), float(x)) / math.pi + 1) * nt / 2)])
        ir, it = int(ri[0]), int(ti[0])
        rlo = F(5, 2) + F(59 * ir, 2 * nr)
        assert rlo**2 < x * x + y * y < (rlo + F(59, 2 * nr)) ** 2
        for j, left in ((it, True), (it + 1, False)):
            tr = q.jet.w.wall
            sn, cs = tr.trig(tr.PI * q.jet.const(F(2 * j, nt) - 1))
            cross = cs * q.jet.const(y) - sn * q.jet.const(x)
            dot = cs * q.jet.const(x) + sn * q.jet.const(y)
            assert dot.lo > 0 and (cross.lo > 0 if left else cross.hi < 0)
        bank, vec, var = sign.bank_for(i)
        data, _ = q.data_at(i, ri, ti, nr, nt, True)
        pre = sign.preparation(bank, vec, data)
        by_curv = scores(pre, var, q.panel(i)[-1]).max(axis=1)
        j = np.argmin(by_curv)
        score, phase = by_curv[j], FRACTIONS[j]
        ok = sign.conditional(i, ri, ti, nr, nt)[0]
        print(a, i, x, f"{score:.6f}", phase, int(ok), sep="\t", flush=True)
        if a == F(56, 25) and not ok:
            refine(i, x, data, ri, ti, nr, nt)


if __name__ == "__main__":
    print(
        "radius\tpanel\tx\tworst_sampled_energy\tcurvature_fraction\twhole_curvature_box_pass"
    )
    for radius in (F(223, 100), F(447, 200), F(56, 25)):
        check(radius)
