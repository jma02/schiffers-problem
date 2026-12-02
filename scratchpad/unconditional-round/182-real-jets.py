"""Enclose supporting positions using both real trace energies and optical flux."""

import json
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

spec = spec_from_file_location("jets", Path(__file__).with_name("172-jet-cert.py"))
jets = module_from_spec(spec)
spec.loader.exec_module(jets)
wall, trace, Iv, Cx, const = jets.wall, jets.trace, jets.Iv, jets.Cx, jets.const


def boxed(x):
    return Cx(Iv(x.real), Iv(x.imag))


def pack(values, axis=0):
    def stack(v):
        return np.stack(np.broadcast_arrays(*v), axis=axis)

    return Iv(stack([q.lo for q in values]), stack([q.hi for q in values]))


def cpack(values, axis=0):
    return Cx(pack([v.re for v in values], axis), pack([v.im for v in values], axis))


def positive_sum(a):
    # Every term is nonnegative. Pairwise or sequential summation of n normal
    # floats incurs at most gamma_n times their exact sum. The additive term
    # covers gradual underflow; n <= 17 throughout this file.
    assert a.shape[1] <= 17 and np.all(a >= 0)
    return Iv(0, np.nextafter(np.sum(a, axis=1) * (1 + 2**-44) + 1e-290, np.inf))


def signed_sum(a):
    return sum((a[:, n] for n in range(a.lo.shape[1])), Iv(0))


@lru_cache(maxsize=8)
def row_bank(a, facet_key=None, expanded=False, adapt=False, extra=()):
    # Stored matrices are two real rows of a square root of M^{-1}. For
    # x+iy multiplying a physical coefficient, the real reading row is (x,-y)
    # after multiplying by exp(-i phi). The orthogonal cos/sin rotation drops
    # out of its squared norm, leaving just the even and odd symbols.
    order = wall.ORDER
    bessel = trace.bessel_rows(a, order)
    assert bessel[-1][1][1] < bessel[-2][1][0] < 0 and 2 * order / a > 2
    assert all(j[0] > 0 for j, _ in bessel)
    s = pack(
        [
            Iv(const(yl).lo, const(yh).hi) / Iv(const(jl).lo, const(jh).hi)
            for (jl, jh), (yl, yh) in bessel
        ]
    )
    n = np.arange(order + 1)
    w = 1.0 + (n > 0)
    result = []
    if facet_key:
        with Path(__file__).with_name("182-weights.json").open() as fp:
            table = json.load(fp)
        if facet_key in table and not expanded:
            candidates = table[facet_key]
        else:
            nx, ny = map(float, facet_key.split(","))
            nearest = sorted(
                (key for key in table if float(key.split(",")[1]) == ny),
                key=lambda key: abs(float(key.split(",")[0]) - nx),
            )[:2]
            candidates = [row for key in nearest for row in table[key]]
        candidates += [(8, 0.8, k) for k in range(0, 16, 2)]
        if adapt:
            (jl, jh), (yl, yh) = trace.bessel_rows(F(43, 20), order)[0]
            old = float((yl + yh) / (jl + jh))
            current = s.mid()[0]
            # Candidate selection only. Quantized multipliers are verified
            # independently for positivity before they can certify a box.
            candidates += [
                (
                    round(
                        256
                        * (
                            lam
                            + current
                            - old
                            + eta * (np.hypot(current, 1) - np.hypot(old, 1))
                        )
                    )
                    / 256,
                    eta,
                    k,
                )
                for lam, eta, k in candidates
            ]
        if expanded:
            candidates += [(lam, 0, 0) for lam in (4, 5, 6, 8, 12, 20)]
    else:
        candidates = [
            (lam, eta, 2 * k)
            for eta in (0, 0.45, 0.8, 0.95)
            for lam in (4, 5, 6, 8, 12, 20, 40)
            for k in (range(8) if eta else (0,))
        ]
    candidates.extend(extra)
    for lam, eta, k in candidates:
        assert 0 <= eta < 1 and lam >= 1
        aa, bb = lam - s * (1 + Iv(eta)), lam - s * (1 - Iv(eta))
        det = aa * bb - Iv(eta).sqr()
        if np.any(aa.lo <= 0) or np.any(det.lo <= 0):
            continue
        u, v, z = bb / det, eta / det, aa / det
        # u-v^2/z=1/aa. Thus the two transformed readings are
        # Re(F) / sqrt(aa) and sqrt(z) * (Im(F)-v/z Re(F)).
        t, h, g = (Iv(w) / aa).sqrt(), (z * w).sqrt(), eta / aa
        sine, cosine = wall.trig(wall.PI * (k / 16))
        phase = Cx(cosine, sine)
        A = phase * boxed(1j**n)
        Lx, Ly = (
            A.re * lam - A.im * (1 + Iv(eta)),
            A.im * lam + A.re * (1 - Iv(eta)),
        )
        mx, my = -(u * Lx + v * Ly) * 0.5, -(v * Lx + z * Ly) * 0.5
        mu = Cx(mx, my) * jets.conj(phase) * w
        budget = sum((-(Lx * mx + Ly * my)[i] * w[i] * 0.5 for i in n), Iv(0))
        # For n>N, s_n<0 by the Bessel recurrence, and lambda>=1.
        # Thus M >= (1-eta)(lambda-s_n)I, while |L|<=lambda+1+eta
        # per unit incident coefficient.
        inv = 1 / (1 - Iv(eta))
        center_tail = (lam + 1 + Iv(eta)) * inv * 0.5
        zero_tail = const(trace.tail_bounds(a, F(5, 2), order)[0, 0])
        budget += (lam + 1 + Iv(eta)).sqr() * inv * 0.25 * zero_tail
        assert budget.lo > 0
        result.append(
            (
                mu,
                t,
                h,
                g,
                jets.conj(phase),
                budget,
                center_tail,
                inv,
                Lx * 0.5,
                Ly * 0.5,
                (lam + 1 + Iv(eta)) * 0.5,
            )
        )

    def stacked(i):
        f = cpack if i in (0, 4) else pack
        return f([row[i] for row in result])

    return tuple(stacked(i) for i in range(11))


def symbols(ri, ti, nr, nt, nx, ny):
    _, _, angles, growth, _, (radial, beta, eta, r, plane, _, _) = jets.jets(
        ri, ti, nr, nt, nx, ny
    )
    size = len(ri)
    zero = Cx(Iv(np.zeros(size)))
    R, B, C = [], [], []
    for n, (base, delta) in enumerate(radial):
        hp = delta + base.timesi()
        rn = n / r
        dr = base * ((beta.sqr() - eta.sqr()) * rn.sqr() - beta.sqr()) + hp * (
            (eta.sqr() - beta.sqr()) / r
        )
        db = (hp - base / r) * (2 * beta * eta * rn)
        rn0 = (base, hp * beta, dr, hp * (-eta))
        bn0 = (zero, base * (eta * rn), db, base * (beta * rn))
        cn, sn = angles[n]
        R.append(rn0)
        B.append(bn0)
        C.append(tuple(x * cn - y * sn for x, y in zip(rn0, bn0)))

    def group(values):
        return [cpack([m[i] for m in values], 1) for i in range(4)]

    incidence = [
        plane,
        plane.timesi() * ny,
        plane * (-Iv(ny).sqr()),
        plane.timesi() * nx,
    ]
    raw = (
        cpack([b for b, _ in radial], 1),
        cpack([d for _, d in radial], 1),
        pack([c for c, _ in angles], 1),
        pack([s for _, s in angles], 1),
        beta,
        eta,
        r,
        plane,
        nx,
        ny,
    )
    return group(R), group(B), group(C), incidence, growth, raw


def proxy(bank, data):
    # Unverified selection of dual functionals. All claimed exclusions are
    # evaluated again from interval coefficients in endpoint().
    R, B, C, inc, _, _ = data
    mid = jets.midpoint
    R, B, C = (np.stack([mid(z) for z in group], axis=-1) for group in (R, B, C))
    mu, t, h, g, phase, budget, _, _ = bank[:8]
    E = np.stack([mid(z) for z in inc], axis=-1)[:, None, :]
    mean = E + np.einsum("bnj,kn->bkj", C, mid(mu))
    mean = np.stack([mean.real, mean.imag], axis=-1).reshape(*mean.shape[:2], 8)
    u = t.mid() ** 2 + (h.mid() * g.mid()) ** 2
    z = h.mid() ** 2
    v = z * g.mid()
    pp = (u - z + 2j * v) * mid(phase)[:, None] ** 2
    gram = np.empty((*mean.shape[:2], 8, 8))
    for i in range(4):
        for j in range(i + 1):
            c = (R[:, :, i] * R[:, :, j].conj() + B[:, :, i] * B[:, :, j].conj()) @ (
                u + z
            ).T
            p = (R[:, :, i] * R[:, :, j] + B[:, :, i] * B[:, :, j]) @ pp.T
            vblock = gram[:, :, 2 * i : 2 * i + 2, 2 * j : 2 * j + 2]
            vblock[:, :, 0, 0] = 0.5 * (c.real + p.real)
            vblock[:, :, 1, 1] = 0.5 * (c.real - p.real)
            vblock[:, :, 0, 1] = 0.5 * (p.imag - c.imag)
            vblock[:, :, 1, 0] = 0.5 * (p.imag + c.imag)
            if i != j:
                gram[:, :, 2 * j : 2 * j + 2, 2 * i : 2 * i + 2] = vblock.swapaxes(
                    -1, -2
                )
    # Eliminate both complex first-order readings before ranging over rho.
    # This preconditioning is only used for witness selection.
    diagonal = np.arange(8)
    gram[:, :, diagonal, diagonal] += (
        1e-14
        * np.maximum(np.max(gram[:, :, diagonal, diagonal], axis=2), 1e-100)[:, :, None]
    )
    block = gram[:, :, :4, :4]
    solution = np.linalg.solve(
        block, np.concatenate([mean[:, :, :4, None], gram[:, :, :4, 4:]], axis=-1)
    )
    left = solution[:, :, :, 0]
    reg = solution[:, :, :, 1:]
    first = (left * mean[:, :, :4]).sum(axis=-1)
    mu = mean[:, :, 4:] - (gram[:, :, 4:, :4] @ left[:, :, :, None])[:, :, :, 0]
    cov = gram[:, :, 4:, 4:] - gram[:, :, 4:, :4] @ reg
    return left, reg, first, mu, cov, budget.mid()


def dual(prepared, idx, rho):
    left, reg, first, mu, cov, budget = prepared
    take = np.arange(len(idx))
    h = (1 - rho)[:, None]
    v = -rho[:, None]
    d = h * mu[idx, :, 0] + v * mu[idx, :, 2]
    e = h * mu[idx, :, 1] + v * mu[idx, :, 3]
    q = (
        cov[idx, :, 0, 0] * h * h
        + 2 * cov[idx, :, 0, 2] * h * v
        + cov[idx, :, 2, 2] * v * v
    )
    s = (
        cov[idx, :, 1, 1] * h * h
        + 2 * cov[idx, :, 1, 3] * h * v
        + cov[idx, :, 3, 3] * v * v
    )
    t = (
        cov[idx, :, 0, 1] * h * h
        + (cov[idx, :, 0, 3] + cov[idx, :, 2, 1]) * h * v
        + cov[idx, :, 2, 3] * v * v
    )
    det = np.maximum(q * s - t * t, 1e-100)
    x = (s * d - t * e) / det
    y = (q * e - t * d) / det
    score = (first[idx] + x * d + y * e) / budget
    sel = np.argmax(score, axis=1)
    x = x[take, sel]
    y = y[take, sel]
    h = h[:, 0]
    v = v[:, 0]
    z = np.stack([h * x, h * y, v * x, v * y], axis=-1)
    short = left[idx, sel] - (reg[idx, sel] @ z[:, :, None])[:, :, 0]
    co = np.stack(
        [short[:, 0] - 1j * short[:, 1], short[:, 2] - 1j * short[:, 3], x - 1j * y],
        axis=-1,
    )
    return sel, co


def endpoint(bank, data, tails, idx, row, coef, rho, square=False):
    _, _, _, _, growth, raw = data
    base, delta, cn, sn, beta, eta, r, plane, nx, ny = raw
    mu, t, h, g, phase, budget, ct, inv = bank[:8]
    l, z, y = [boxed(v) for v in coef.T]
    s = [l, z, y * (1 - Iv(rho)), y * (-rho)]
    ell, z, y, v = [c[:, None] for c in s]
    b, e, rr = beta[idx, None], eta[idx, None], r[idx, None]
    rn = (1 / rr) * np.arange(wall.ORDER + 1)
    d = b.sqr() - e.sqr()
    P = ell + y * (d * rn.sqr() - b.sqr())
    Q = z * b - v * e - y * (d / rr)
    V = y * (2 * b * e * rn)
    T = (z * e + v * b) * rn - V / rr
    rs = base[idx] * (P + Q.timesi()) + delta[idx] * Q
    bs = base[idx] * (T + V.timesi()) + delta[idx] * V
    src = rs * cn[idx] - bs * sn[idx]
    ip = (
        plane[idx]
        * (s[0] + s[1].timesi() * ny - s[2] * Iv(ny).sqr() + s[3].timesi() * nx)
    ).re
    grow = sum((Iv(c.absup()) * v for c, v in zip(s, growth)), Iv(0))
    if square:
        # Add twice the witness to the physical quadratic inequality before
        # completing the square. This combines the near-resonant monopole
        # terms ahead of M_0^{-1}, preserving their cancellation on a box.
        lx, ly, length = bank[8:]
        ca = src * phase[row, None]
        sa = (rs * sn[idx] + bs * cn[idx]) * phase[row, None]
        xr = ca.re + lx[row]
        xi = ly[row] - ca.im + g[row] * xr
        yr = sa.re
        yi = g[row] * yr - sa.im
        cost = positive_sum(
            (
                (xr * t[row]).sqr()
                + (xi * h[row]).sqr()
                + (yr * t[row]).sqr()
                + (yi * h[row]).sqr()
            ).hi
        )
        half = length[row]
        tail = inv[row] * (
            grow.sqr() * tails[2, 4][idx]
            + 2 * half * grow * tails[1, 2][idx]
            + half.sqr() * tails[0, 0][idx]
        )
        return (2 * ip - cost - tail).lo > 0
    val = ip + signed_sum((src * mu[row]).re)
    var = Iv(0)
    for val_sym in (rs, bs):
        q = val_sym * phase[row, None]
        var += positive_sum(
            ((q.re * t[row]).sqr() + ((q.im - g[row] * q.re) * h[row]).sqr()).hi
        )
    e = ct[row] * grow * tails[1, 2][idx]
    var += inv[row] * grow.sqr() * tails[2, 4][idx]
    return (val - e - (var * budget[row]).sqrt()).lo > 0


def test(a, facet, ri, ti, nr, nt, ranked, extra=(), rho_min=0.0):
    nx, ny, _ = facet
    anchors = tuple(F(i, 8) for i in range(20, 33)) + tuple(map(F, (5, 6, 8, 12, 16)))
    lower = wall.START + (wall.END - wall.START) * ri / nr
    ix = np.searchsorted(list(map(float, anchors)), lower, side="right") - 1
    tails = {
        k: wall.choice([jets.tail_table(a, r)[k] for r in anchors], ix)
        for k in [(1, 2), (2, 4), (0, 0)]
    }
    bank = row_bank(
        a,
        f"{nx:g},{ny:g}" if ranked else None,
        expanded=ranked in ("expanded", "adaptive", "deep", "square"),
        adapt=ranked in ("adaptive", "deep", "square"),
        extra=extra,
    )
    data = symbols(ri, ti, nr, nt, nx, ny)
    prepared = proxy(bank, data)
    idx = np.arange(len(ri))
    # A curved supporting boundary can impose a positive minimum curvature.
    assert 0 <= rho_min <= 1 and F(float(rho_min)) == F(rho_min)
    lo = np.full(len(ri), float(rho_min))
    hi = np.ones(len(ri))
    passed = np.ones(len(ri), bool)
    max_curve_depth = 12 if ranked in ("deep", "square") else 7

    def check(ii, row, coef, rho):
        return endpoint(
            bank, data, tails, ii, row, coef, rho, square=ranked == "square"
        )

    for depth in range(max_curve_depth + 1):
        if not len(idx):
            break
        divide = []
        failed = []
        for start in range(0, len(idx), 128):
            sl = slice(start, start + 128)
            ii = idx[sl]
            mid = (lo[sl] + hi[sl]) * 0.5
            row, coef = dual(prepared, ii, mid)
            good = check(ii, row, coef, lo[sl]) & check(ii, row, coef, hi[sl])
            bad = np.flatnonzero(~good)
            if len(bad) and depth < max_curve_depth:
                midpass = check(ii[bad], row[bad], coef[bad], mid[bad])
                divide.extend(start + bad[midpass])
                failed.extend(ii[bad[~midpass]])
            else:
                failed.extend(ii[bad])
        passed[failed] = False
        ix2 = np.asarray(divide, dtype=int)
        ix2 = ix2[passed[idx[ix2]]]
        mid = (lo[ix2] + hi[ix2]) * 0.5
        idx = np.repeat(idx[ix2], 2)
        lo = np.column_stack((lo[ix2], mid)).ravel()
        hi = np.column_stack((mid, hi[ix2])).ravel()
    return passed


def certify(a, facet, guards=(), limit=13, ranked=False):
    assert jets.far_bound(a) < 1
    return certify_annulus(a, facet, guards=guards, limit=limit, ranked=ranked)


def certify_annulus(a, facet, guards=(), limit=13, ranked=False, extra=()):
    """Exclude supporting-contact positions from the given half-plane at r <= 32."""

    nx, ny, edge = facet
    assert F(edge) > 0 and F(edge) ** 2 > F(5, 2) ** 2 * (F(nx) ** 2 + F(ny) ** 2)
    old, _ = trace.trace_data(a, jets.LAM, radius=F(5, 2), order=wall.ORDER)
    nr, nt = 64, 128
    ri, ti = np.indices((nr, nt)).reshape(2, -1)
    if not ny:
        keep = ti >= nt // 2
        ri, ti = ri[keep], ti[keep]
    for depth in range(limit + 1):
        keep = wall.geometry(ri, ti, nr, nt, nx, ny).hi >= edge
        for gx, gy, cap in guards:
            keep &= wall.geometry(ri, ti, nr, nt, gx, gy).lo < cap
        ri, ti = ri[keep], ti[keep]
        bad = []
        if len(ri) > 1000000:
            raise ValueError("polar subdivision limit")
        for j in range(0, len(ri), 512):
            sl = slice(j, j + 512)
            rr, tt = ri[sl], ti[sl]
            old_ok = jets.certify_boxes(a, old, facet, rr, tt, nr, nt)
            index = np.flatnonzero(~old_ok)
            # At coarse polar levels, let the polar mesh subdivide first.
            if len(index) and depth >= 4:
                passed = test(a, facet, rr[index], tt[index], nr, nt, ranked, extra)
                index = index[~passed]
            bad.extend(j + index)
        print(
            f"support {facet} level {depth}, {len(ri)} boxes, {len(bad)} unresolved",
            flush=True,
        )
        if not bad:
            return
        ri = 2 * np.repeat(ri[bad], 4) + np.tile([0, 0, 1, 1], len(bad))
        ti = 2 * np.repeat(ti[bad], 4) + np.tile([0, 1, 0, 1], len(bad))
        nr *= 2
        nt *= 2
    raise ValueError("unresolved wall positions")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("a", type=F)
    parser.add_argument("nx", type=float)
    parser.add_argument("ny", type=float)
    parser.add_argument("edge", type=float)
    parser.add_argument("--guard", type=float, nargs=3, action="append", default=[])
    parser.add_argument("--ranked", action="store_true")
    args = parser.parse_args()
    wall.verify_constants()
    certify(
        args.a, (args.nx, args.ny, args.edge), guards=args.guard, ranked=args.ranked
    )
