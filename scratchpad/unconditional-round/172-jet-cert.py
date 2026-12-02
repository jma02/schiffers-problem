"""Certify exclusion of a supporting soft wall over a full exterior half-plane.

At a contact, U=U_tau=0 and (1-rho) U_tautau - rho U_v=0 for some rho
in [0,1]. The third test eliminates the first two measurements from the trace
ball. Its remaining quadratic is verified on the entire positive curvature ray.
"""

import argparse
from fractions import Fraction as F
from functools import lru_cache
from importlib import util
from math import comb
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
spec = util.spec_from_file_location("wall", HERE / "165-wall-support.py")
wall = util.module_from_spec(spec)
spec.loader.exec_module(wall)
Cx, Iv, const, trace = wall.Cx, wall.Iv, wall.const, wall.trace
conj, midpoint = wall.cconj, wall.midpoint
LAM = tuple(
    map(
        F,
        (
            "2",
            "2.5",
            "3",
            "3.5",
            "4",
            "5",
            "6",
            "8",
            "10",
            "12",
            "16",
            "20",
            "24",
            "32",
            "48",
        ),
    )
)
WEIGHTS = (0, 1, 2, 1)


@lru_cache(maxsize=128)
def tail_table(a, r):
    """Extend the exact geometric majorant of 162 to four angular powers."""
    N = wall.ORDER
    tails = trace.tail_bounds(a, r, N)
    cx, cr = trace.ratio_previous(N, a), trace.ratio_previous(N, r)
    inverse = 1 / (2 * N / a - cx)
    quotient = (2 * N / r + cr) * inverse
    # For j=2 the geometric majorant for all modes N+l has ratio z^l.
    z = quotient**2
    s0 = z / (1 - z)
    raw = (
        s0,
        z / (1 - z) ** 2,
        z * (1 + z) / (1 - z) ** 3,
        z * (1 + 4 * z + z * z) / (1 - z) ** 4,
        z * (1 + 11 * z + 11 * z * z + z**3) / (1 - z) ** 5,
    )
    for p in (3, 4):
        poly = sum(
            comb(p, l) * (1 + N / r) ** (p - l) * raw[l] / r**l for l in range(p + 1)
        )
        tails[2, p] = tails[2, 0] * poly / s0
    return {key: Iv(0, const(val).hi) for key, val in tails.items()}


def inflate(z, radius):
    err = Iv(-radius.hi, radius.hi)
    return Cx(z.re + err, z.im + err)


def jets(ri, ti, nr, nt, nx, ny):
    """Paired signed-order symbols R +/- i B of (U,U_tau,U_tautau,U_v)."""
    lo, hi, theta, ir, it = wall.dyadic_indices(ri, ti, nr, nt)
    sn, cn = wall.trig(theta)
    r = Iv(lo, hi)[ir]
    beta = (ny * cn - nx * sn)[it]
    eta = (-ny * sn - nx * cn)[it]
    bs, es, mixed = beta.sqr(), eta.sqr(), beta * eta
    sine, cosine = wall.trig(r * cn[it])
    plane = Cx(cosine, sine)
    left = wall.hankel(lo, wall.ORDER + 2)
    mid = wall.hankel((lo + hi) / 2, wall.ORDER + 1)
    width = Iv((hi - lo) / 2)
    zero = Cx(Iv(np.zeros_like(ri, dtype=float)))
    even, odd, center, radial = [], [], [], []
    phase_s, phase_c = wall.trig(Iv((lo + hi) / 2))
    remove_phase = Cx(phase_c, -phase_s)
    for n in range(wall.ORDER + 1):
        hpmid = -mid[1] if n == 0 else (mid[n - 1] - mid[n + 1]) * 0.5
        h = inflate(mid[n], width * Iv(left[n + 1].absup()))[ir]
        hp = inflate(hpmid, width * Iv(left[n + 2].absup()))[ir]
        # Remove the common outgoing phase from both the Hankel values and
        # the prescribed incident wave. e = exp(-ir)(H'-iH) is slowly varying.
        hmid = mid[n] * remove_phase
        emid = (hpmid - mid[n].timesi()) * remove_phase
        l = Iv(lo)
        M = Iv(left[n].absup())
        E = Iv((M + Iv(left[n + 1].absup())).hi)
        for _ in range(2):
            # e'=-(2i+1/r)e + (n^2/r^2 - i/r) exp(-ir)H.
            de = (2 + 1 / l) * E + ((n / l).sqr() + 1 / l) * M
            E = Iv(np.minimum(E.hi, (Iv(emid.absup()) + width * de).hi))
        de = (2 + 1 / l) * E + ((n / l).sqr() + 1 / l) * M
        radial.append((inflate(hmid, width * E)[ir], inflate(emid, width * de)[ir]))
        nradius = n / r
        dr = h * ((bs - es) * nradius.sqr() - bs) + hp * ((es - bs) / r)
        db = (hp - h / r) * (2 * mixed * nradius)
        R = (h, hp * beta, dr, hp * (-eta))
        B = (zero, h * (eta * nradius), db, h * (beta * nradius))
        st, ct = wall.trig(theta * n)
        even.append(R)
        odd.append(B)
        center.append((ct[it], st[it]))
    # |paired symbol| and sqrt(|R|^2+|B|^2) are <= C_i H (1+n/r)^p_i.
    # |H'| <= (1+n/r)|H|, radial ODE |H''| <= 2(1+n/r)^2 |H|.
    # For the Hessian, 2(beta^2+eta^2+2|beta eta|) <= 4|v|^2.
    norm1 = Iv(abs(nx)) + abs(ny)
    growth = [Iv(1), 2 * norm1, 4 * (Iv(nx).sqr() + Iv(ny).sqr()), 2 * norm1]
    incidence = [
        plane,
        plane.timesi() * ny,
        plane * (-Iv(ny).sqr()),
        plane.timesi() * nx,
    ]
    phase_s, phase_c = wall.trig(r * (cn[it] - 1))
    return (
        even,
        odd,
        center,
        growth,
        incidence,
        (radial, beta, eta, r, Cx(phase_c, phase_s), nx, ny),
    )


def approximate_rows(rows, data):
    even, odd, center, _, incidence, _ = data
    R, B = (
        np.array([[midpoint(z) for z in mode] for mode in seq]) for seq in (even, odd)
    )
    C = np.array(
        [
            (R[n] * cn.mid() - B[n] * sn.mid()) * 1j ** (n % 4)
            for n, (cn, sn) in enumerate(center)
        ]
    )
    inc = np.array([midpoint(z) for z in incidence]).T
    # Pick x in the same exp(-ir) convention as the verified rows.
    rotation = np.exp(-1j * data[-1][3].mid())
    scores, solutions = [], []
    for lam, q, t0 in rows:
        w = [s.mid() for s in q]
        mean = inc - (lam.mid() + 1j) / 2 * np.einsum("n,nib->bi", w, C)
        mean *= rotation[:, None]
        G = sum(np.einsum("n,nib,njb->bij", w, V, V.conj()) for V in (R, B))
        G0 = G[:, :2, :2]
        # Weight choice only. Exact inequalities below independently verify it.
        solve = np.linalg.solve(
            G0, np.concatenate((mean[:, :2, None], G[:, :2, 2:]), axis=2)
        )
        solutions.append(solve)
        rem = (1 + lam.mid() ** 2) * t0.mid() / 4 - np.einsum(
            "bi,bi->b", mean[:, :2].conj(), solve[:, :, 0]
        ).real
        mu = mean[:, 2:] - (G[:, 2:, :2] @ solve[:, :, :1])[:, :, 0]
        cov = G[:, 2:, 2:] - G[:, 2:, :2] @ solve[:, :, 1:]
        d0 = abs(mu[:, 0]) ** 2 - rem * cov[:, 0, 0].real
        d1 = abs(mu[:, 1]) ** 2 - rem * cov[:, 1, 1].real
        cross = (mu[:, 0] * mu[:, 1].conj() - rem * cov[:, 0, 1]).real
        scale0 = np.maximum(cov[:, 0, 0].real, 1e-50)
        scale1 = np.maximum(cov[:, 1, 1].real, 1e-50)
        gap = (np.sqrt(np.maximum(d0, 0) * np.maximum(d1, 0)) - cross) / np.sqrt(
            scale0 * scale1
        )
        scores.append(
            np.maximum(-rem, np.minimum(np.minimum(d0 / scale0, d1 / scale1), gap))
        )
    pick = np.argmax(scores, axis=0)
    return pick, np.array(solutions)[pick, np.arange(len(pick))]


def certify_joint(rows, tails, data, jet_error=0.0):
    _, _, C, growth, _, geometry = data
    radial, beta, eta, r, plane, nx, ny = geometry
    selected, fit = approximate_rows(rows, data)

    # Recenter the coefficient ball by A_low^* x, and subtract the fixed
    # approximate row regressions from both remaining observations. All
    # choices below are ordinary binary64 constants in the interval proof.
    def boxed(z):
        return Cx(Iv(z.real), Iv(z.imag))

    xp = [boxed(fit[:, j, 0].conj()) for j in range(2)]
    regress = [[boxed(fit[:, j, i + 1].conj()) for j in range(2)] for i in range(2)]
    zero, one = Cx(Iv(0)), Cx(Iv(1))
    coeff = [
        (*xp, zero, zero),
        (-regress[0][0], -regress[0][1], one, zero),
        (-regress[1][0], -regress[1][1], zero, one),
    ]
    mix = beta * eta
    diff = beta.sqr() - eta.sqr()
    beta2 = beta.sqr()

    lam = wall.choice([row[0] for row in rows], selected)
    t0 = wall.choice([row[2] for row in rows], selected)
    q = [
        wall.choice([row[1][n] for row in rows], selected)
        for n in range(wall.ORDER + 1)
    ]
    # Row 0 is x^* A_low, rows 1,2 are D_h,D_v after regression.
    orders = [1, 2, 1]
    grow = [Iv(xp[0].absup()) + Iv(xp[1].absup()) * growth[1]]
    for j in range(2):
        grow.append(
            growth[2 + j]
            + Iv(regress[j][0].absup())
            + Iv(regress[j][1].absup()) * growth[1]
        )
    sources = [Cx(Iv(0)) for _ in range(3)]
    G = [[Cx(Iv(0)) for _ in range(3)] for _ in range(3)]
    # Transform each angular symbol *before* computing its norm, retaining the
    # cancellation between normal derivative and pressure in the forward cone.
    for n, w in enumerate(q):
        base, delta = radial[n]
        rn = n / r
        rs, bs = [], []
        for ell, z, y, v in coeff:
            P = ell + y * (diff * rn.sqr() - beta2)
            Q = z * beta - v * eta - y * (diff / r)
            V = y * (2 * mix * rn)
            T = (z * eta + v * beta) * rn - V / r
            rs.append(base * (P + Q.timesi()) + delta * Q)
            bs.append(base * (T + V.timesi()) + delta * V)
        cn, sn = C[n]
        for i in range(3):
            sources[i] = sources[i] + (rs[i] * cn - bs[i] * sn).timesi(n) * w
            for j in range(i + 1):
                g = (
                    Cx(rs[i].abs2() + bs[i].abs2())
                    if i == j
                    else rs[i] * conj(rs[j]) + bs[i] * conj(bs[j])
                )
                G[i][j] = G[i][j] + g * w
    mu = [
        plane * (ell + z.timesi() * ny - y * Iv(ny).sqr() + v.timesi() * nx)
        for ell, z, y, v in coeff
    ]
    for i in range(3):
        source = inflate(sources[i], grow[i] * tails[1, orders[i]])
        mu[i] = mu[i] - source * Cx(lam, Iv(1)) * 0.5
        if jet_error:
            # Independent additive errors in the four physical readings.
            cost = sum((Iv(c.absup()) for c in coeff[i]), Iv(0)) * Iv(jet_error)
            mu[i] = inflate(mu[i], cost)
        for j in range(i + 1):
            err = grow[i] * grow[j] * tails[2, orders[i] + orders[j]]
            if j == i:
                G[i][i] = Cx(G[i][i].re + Iv(0, err.hi))
            else:
                G[i][j] = inflate(G[i][j], err)
    # For A_low delta = -m_low, ||delta+A_low^*x||^2 <= rem.
    rem = (1 + lam.sqr()) * t0 / 4 - 2 * mu[0].re + G[0][0].re
    h, v = mu[1] - G[1][0], mu[2] - G[2][0]
    dh = (h.abs2() - rem * G[1][1].re).lo
    dv = (v.abs2() - rem * G[2][2].re).lo
    cross = ((v * conj(h)).re - rem * G[2][1].re).hi
    root = (Iv(np.maximum(dh, 0)) * Iv(np.maximum(dv, 0))).sqrt().lo
    return (rem.hi < 0) | ((dh > 0) & (dv > 0) & (cross < root))


def certify_boxes(a, rows, facet, ri, ti, nr, nt, old_test=True, jet_error=0.0):
    nx, ny, _ = facet
    anchors = tuple(F(i, 8) for i in range(20, 33)) + tuple(map(F, (5, 6, 8, 12, 16)))
    lower = wall.START + (wall.END - wall.START) * ri / nr
    idx = np.searchsorted([float(r) for r in anchors], lower, side="right") - 1
    tables = [tail_table(a, r) for r in anchors]
    tails = {k: wall.choice([t[k] for t in tables], idx) for k in tables[0]}
    passed = np.zeros(len(ri), dtype=bool)
    if old_test:
        p, modes = wall.coefficients(ri, ti, nr, nt, nx, ny)
        passed = wall.cert_margin(rows, tails, p, modes, nx, ny, jet_error) > 0
    if not passed.all():
        keep = ~passed
        data = jets(ri[keep], ti[keep], nr, nt, nx, ny)
        passed[keep] = certify_joint(
            rows, {k: v[keep] for k, v in tails.items()}, data, jet_error
        )
    return passed


@lru_cache(maxsize=32)
def far_bound(a):
    """Scattered-field triangle bound using the fixed circle at radius 32."""
    radius, order = F(32), wall.ORDER
    hankel = wall.load_file("164-hankel")
    values = hankel.point_enclosure(float(radius), order)
    square = [
        sum(F(max(-low, high), hankel.SCALE) ** 2 for low, high in pair)
        for pair in values
    ]
    tails = trace.tail_bounds(a, radius, order)
    bounds = []
    for lam, row in trace.weight_rows(a, LAM, order):
        q = [hi for _, hi in row]
        t0 = sum(q, tails[0, 0])
        t1 = sum((w * trace.usqrt(h2) for w, h2 in zip(q, square)), tails[1, 0])
        t2 = sum((w * h2 for w, h2 in zip(q, square)), tails[2, 0])
        bounds.append(trace.usqrt(1 + lam * lam) * (t1 + trace.usqrt(t0 * t2)) / 2)
    return min(bounds)


def certify_facet(a, facet, max_depth=13, box_limit=1000000, guards=(), jet_error=0.0):
    assert far_bound(F(a)) < 1
    return certify_annulus(a, facet, max_depth, box_limit, guards, jet_error)


def certify_annulus(
    a, facet, max_depth=13, box_limit=1000000, guards=(), jet_error=0.0, *, multipliers=None
):
    """Exclude supporting contacts from the specified half-plane through radius 32."""
    a = F(a)
    rows, _ = trace.trace_data(
        a, LAM if multipliers is None else multipliers, radius=F(5, 2), order=wall.ORDER
    )
    nx, ny, edge = facet
    assert F(edge) > 0 and F(edge) ** 2 > F(5, 2) ** 2 * (F(nx) ** 2 + F(ny) ** 2)
    nr, nt = 64, 128
    ri, ti = np.indices((nr, nt)).reshape(2, -1)
    if ny == 0:
        keep = ti >= nt // 2
        ri, ti = ri[keep], ti[keep]  # Reflection fixes the axial supporting half-plane.
    for depth in range(max_depth + 1):
        keep = wall.geometry(ri, ti, nr, nt, nx, ny).hi >= edge
        for gx, gy, cap in guards:
            keep &= wall.geometry(ri, ti, nr, nt, gx, gy).lo < cap
        ri, ti = ri[keep], ti[keep]
        if len(ri) > box_limit:
            raise ValueError(f"box limit at depth {depth}: {len(ri)}")
        bad = []
        for start in range(0, len(ri), 512):
            sl = slice(start, start + 512)
            ok = certify_boxes(
                a, rows, facet, ri[sl], ti[sl], nr, nt, jet_error=jet_error
            )
            bad.extend(start + np.flatnonzero(~ok))
        print(
            f"support {facet} level {depth}, {len(ri)} boxes, {len(bad)} unresolved",
            flush=True,
        )
        if not bad:
            return True
        ri = 2 * np.repeat(ri[bad], 4) + np.tile([0, 0, 1, 1], len(bad))
        ti = 2 * np.repeat(ti[bad], 4) + np.tile([0, 1, 0, 1], len(bad))
        nr, nt = 2 * nr, 2 * nt
    raise ValueError("Support not certified within depth limit")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("a", type=F, nargs="?", default=F(2))
    p.add_argument("nx", type=float, nargs="?", default=1.0)
    p.add_argument("ny", type=float, nargs="?", default=0.0)
    p.add_argument("edge", type=float, nargs="?", default=5.5)
    args = p.parse_args()
    wall.verify_constants()
    certify_facet(args.a, (args.nx, args.ny, args.edge))
