"""Support exclusions after completing squares in all positive angular orders."""

import json
import sys
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
polygon = import_module("204-face-cones")
w = polygon.walls
Iv, Cx, const = w.Iv, w.Cx, w.const
mid = w.jets.midpoint


@lru_cache(maxsize=128)
def bank(a, nx, ny):
    # These are witness choices only. Positivity for every positive angular
    # order, finite matrices, and infinite tails are verified independently.
    if ny and nx > 0:
        params = [
            (5, 0.375, 8),
            (4.75, 0.3125, 8.5),
            (6, 0.375, 8),
            (5, 0.25, 7),
            (7, 0.375, 8.5),
            (9, 0.5, 7),
            (5, 0.3125, 9.5),
            (4.5, 0.25, 8),
        ]
    elif ny:
        params = [
            (5, 0.3125, 5),
            (4.75, 0.3125, 6.5),
            (5, 0.375, 7),
            (5.5, 0.375, 8.5),
            (6, 0.5, 8),
            (6, 0.5, 5),
            (5, 0.375, 4),
            (5.25, 0.3125, 7.5),
        ]
    elif nx > 0:
        params = [
            (5.5, 0.625, 7.25),
            (5.75, 0.625, 7),
            (6, 0.625, 7.5),
            (6.5, 0.625, 7),
            (5.25, 0.5625, 7.5),
            (7, 0.625, 7),
        ]
    else:
        params = [
            (5.5, 0.5625, -2),
            (6, 0.5, -2),
            (7, 0.5, 3),
            (6, 0.5, 6),
            (6.5, 0.625, 0),
            (7, 0.625, -4),
            (8, 0.625, -4),
        ]
    key = f"{nx:g},{ny:g}"
    with Path(__file__).with_name("208-weights.json").open() as file:
        trained = json.load(file)
    groups = ["base"]
    if a > F(219, 100):
        groups.append("higher")
    if w.wall.ORDER == 24:
        groups.append("fitted")
    for group in groups:
        params.extend(
            (l / 32, e / 256, k / 16) for l, e, k in trained[group].get(key, ())
        )
    bessel = w.trace.bessel_rows(a, w.wall.ORDER)
    assert all(jl > 0 for (jl, _), _ in bessel)
    assert bessel[-1][1][1] < bessel[-2][1][0] < 0 and 2 * w.wall.ORDER / a > 2
    s = w.pack(
        [
            Iv(const(yl).lo, const(yh).hi) / Iv(const(jl).lo, const(jh).hi)
            for (jl, jh), (yl, yh) in bessel
        ]
    )
    n = np.arange(w.wall.ORDER + 1)
    result = []
    for lam, eta, k in params:
        assert lam >= 1 and 0 <= eta < 1
        aa, bb = lam - s * (1 + Iv(eta)), lam - s * (1 - Iv(eta))
        ah, bh = aa[1:], bb[1:]
        det = ah * bh - Iv(eta).sqr()
        assert np.all(ah.lo > 0) and np.all(det.lo > 0)
        u, v, z = bh / det, eta / det, ah / det
        sin, cos = w.wall.trig(w.wall.PI * (k / 16))
        phase = Cx(cos, sin)
        drive = phase * w.boxed(1j**n)
        lx = (drive.re * lam - drive.im * (1 + Iv(eta))) * 0.5
        ly = (drive.im * lam + drive.re * (1 - Iv(eta))) * 0.5
        # The factor 2 is the squared cosine incidence normalization at n>0.
        t, h, g = (2 / ah).sqrt(), (z * 2).sqrt(), eta / ah
        mu = (
            Cx(-(u * lx[1:] + v * ly[1:]), -(v * lx[1:] + z * ly[1:]))
            * w.jets.conj(phase)
            * 2
        )
        budget = (
            sum(
                (
                    u[i] * lx[1 + i].sqr()
                    + 2 * v[i] * lx[1 + i] * ly[1 + i]
                    + z[i] * ly[1 + i].sqr()
                    for i in range(len(n) - 1)
                ),
                Iv(0),
            )
            * 2
        )
        result.append(
            (
                w.jets.conj(phase),
                lx,
                ly,
                t,
                h,
                g,
                aa[0],
                bb[0],
                Iv(-eta),
                1 / (1 - Iv(eta)),
                (lam + 1 + Iv(eta)) * 0.5,
                mu,
                budget,
            )
        )
    return tuple(
        (w.cpack if i in (0, 11) else w.pack)([r[i] for r in result])
        for i in range(len(result[0]))
    )


def prepare(bank, data):
    R, B, C, inc, _, _ = data
    R, B, C = (np.stack([mid(z) for z in group], axis=-1) for group in (R, B, C))
    ph, lx, ly, t, h, g, aa, bb, off, _, _, mu, budget = bank
    pressure = np.stack([mid(z) for z in inc], axis=-1)[:, None, :]
    Z0 = pressure + np.einsum("bni,kn->bki", C[:, 1:, :], mid(mu))
    Z1 = R[:, None, 0, :] * mid(ph)[None, :, None]
    Z = np.stack((Z0, Z1, 1j * Z1), axis=-1)
    Z = np.stack((Z.real, Z.imag), axis=-2).reshape(*Z.shape[:2], 8, 3)
    R, B = R[:, 1:, :], B[:, 1:, :]
    u = t.mid() ** 2 + (h.mid() * g.mid()) ** 2
    z = h.mid() ** 2
    v = z * g.mid()
    pseudo = (u - z + 2j * v) * mid(ph)[:, None] ** 2
    gram = np.empty((*Z.shape[:2], 8, 8))
    for i in range(4):
        for j in range(i + 1):
            c = (R[:, :, i] * R[:, :, j].conj() + B[:, :, i] * B[:, :, j].conj()) @ (
                u + z
            ).T
            q = (R[:, :, i] * R[:, :, j] + B[:, :, i] * B[:, :, j]) @ pseudo.T
            block = gram[:, :, 2 * i : 2 * i + 2, 2 * j : 2 * j + 2]
            block[:, :, 0, 0] = (c.real + q.real) * 0.5
            block[:, :, 1, 1] = (c.real - q.real) * 0.5
            block[:, :, 0, 1] = (q.imag - c.imag) * 0.5
            block[:, :, 1, 0] = (q.imag + c.imag) * 0.5
            if i != j:
                gram[:, :, 2 * j : 2 * j + 2, 2 * i : 2 * i + 2] = block.swapaxes(
                    -1, -2
                )
    H = np.array(
        [
            [-budget.mid(), lx.mid()[:, 0], ly.mid()[:, 0]],
            [lx.mid()[:, 0], aa.mid(), off.mid()],
            [ly.mid()[:, 0], off.mid(), bb.mid()],
        ]
    ).transpose(2, 0, 1)
    return gram, Z, H


def witness(prep, idx, rho, rank=0):
    gram, Z, H = prep
    n = len(idx)
    T = np.zeros((n, 6, 8))
    T[:, :4, :4] = np.eye(4)
    T[:, 4, 4] = T[:, 5, 5] = 1 - rho
    T[:, 4, 6] = T[:, 5, 7] = -rho
    T = T[:, None, :, :]
    D = T @ Z[idx]
    projected = T @ gram[idx] @ T.swapaxes(-1, -2)
    diag = np.arange(6)
    projected[:, :, diag, diag] += 1e-13 * np.maximum(
        projected[:, :, diag, diag].max(axis=2, keepdims=True), 1e-100
    )
    coef = np.linalg.solve(projected, D)
    residual = H[None] + D.swapaxes(-1, -2) @ coef
    scores = np.linalg.eigvalsh(residual)[:, :, 0]
    row = np.argsort(scores, axis=1)[:, -1 - rank]
    co = coef[np.arange(n), row]
    selected = residual[np.arange(n), row]
    center = np.zeros((n, 2))
    good = scores[np.arange(n), row] > 0
    center[good] = np.linalg.solve(
        selected[good, 1:, 1:], -selected[good, 1:, 0, None]
    )[:, :, 0]
    c = co[:, ::2, :] - 1j * co[:, 1::2, :]
    c[:, :, 0] += np.einsum("bij,bj->bi", c[:, :, 1:], center)
    return row, c, center


def endpoint(bank, data, tails, idx, row, coef, center, rho):
    """Strict positivity of a 3-by-3 homogeneous real form on this box."""
    _, _, _, _, growth, raw = data
    base, delta, cn, sn, beta, eta, r, plane, nx, ny = raw
    ph, lx, ly, t, h, g, aa, bb, off, inv, half, _, _ = bank
    b = beta[idx, None]
    e = eta[idx, None]
    rr = r[idx, None]
    rn = (1 / rr) * np.arange(w.wall.ORDER + 1)
    diff = b.sqr() - e.sqr()
    mass = [
        [Iv(0), lx[row, 0], ly[row, 0]],
        [lx[row, 0], aa[row], off[row]],
        [ly[row, 0], off[row], bb[row]],
    ]
    # Shift the monopole to its most restrictive midpoint value. This
    # triangular change of homogeneous variables has determinant one.
    cx, cy = Iv(center[:, 0]), Iv(center[:, 1])
    mass[0][0] = (
        aa[row] * cx.sqr()
        + bb[row] * cy.sqr()
        + 2 * off[row] * cx * cy
        + 2 * lx[row, 0] * cx
        + 2 * ly[row, 0] * cy
    )
    mass[1][0] = lx[row, 0] + aa[row] * cx + off[row] * cy
    mass[2][0] = ly[row, 0] + off[row] * cx + bb[row] * cy
    linear = []
    squares = []
    for j in range(3):
        l, z, y = (w.boxed(v) for v in coef[:, :, j].T)
        s = [l, z, y * (1 - Iv(rho)), y * (-rho)]
        ell, z, y, v = [term[:, None] for term in s]
        P = ell + y * (diff * rn.sqr() - b.sqr())
        Q = z * b - v * e - y * (diff / rr)
        V = y * (2 * b * e * rn)
        T = (z * e + v * b) * rn - V / rr
        rs = base[idx] * (P + Q.timesi()) + delta[idx] * Q
        bs = base[idx] * (T + V.timesi()) + delta[idx] * V
        ca = (rs * cn[idx] - bs * sn[idx]) * ph[row, None]
        sa = (rs * sn[idx] + bs * cn[idx]) * ph[row, None]
        ip = (
            plane[idx]
            * (s[0] + s[1].timesi() * ny - s[2] * Iv(ny).sqr() + s[3].timesi() * nx)
        ).re
        linear.append(
            [ip + ca.re[:, 0] * cx - ca.im[:, 0] * cy, ca.re[:, 0], -ca.im[:, 0]]
        )
        xr = ca.re[:, 1:]
        xi = -ca.im[:, 1:]
        if j == 0:
            xr = xr + lx[row, 1:]
            xi = xi + ly[row, 1:]
        yr = sa.re[:, 1:]
        squares.append(
            [
                xr * t[row],
                (xi + g[row] * xr) * h[row],
                yr * t[row],
                (g[row] * yr - sa.im[:, 1:]) * h[row],
            ]
        )
        grow = sum((Iv(q.absup()) * v for q, v in zip(s, growth)), Iv(0))
        cost = grow.sqr() * tails[2, 4][idx]
        if j == 0:
            cost = (
                cost
                + 2 * half[row] * grow * tails[1, 2][idx]
                + half[row].sqr() * tails[0, 0][idx]
            )
        # ||sum u_j d_j||^2 <= 3 sum u_j^2 ||d_j||^2 in the tail Hilbert space.
        mass[j][j] = mass[j][j] - 3 * inv[row] * cost
    for i in range(3):
        for j in range(i + 1):
            cost = sum(
                (x.sqr() if i == j else x * y for x, y in zip(squares[i], squares[j])),
                Iv(0),
            )
            mass[i][j] = mass[i][j] + linear[i][j] + linear[j][i] - w.signed_sum(cost)
    # Positive definiteness by interval elimination, using only positive pivots.
    a = mass[0][0]
    b = mass[1][0]
    c = mass[2][0]
    d = mass[1][1]
    e = mass[2][1]
    f = mass[2][2]
    # Use the two-by-two monopole block first. Each determinant is polynomial.
    df = d * f - e.sqr()
    det = a * df - b.sqr() * f - c.sqr() * d + 2 * b * c * e
    return (d.lo > 0) & (df.lo > 0) & (det.lo > 0)


def excludes(a, facet, ri, ti, nr, nt):
    nx, ny, _ = facet
    anchors = tuple(F(i, 8) for i in range(20, 33)) + tuple(map(F, (5, 6, 8, 12, 16)))
    if a > F(219, 100) and (nx, ny) == (-0.5625, 1):
        anchors = tuple(sorted(set(anchors) | {F(i, 64) for i in range(208, 241)}))
    lower = w.wall.START + (w.wall.END - w.wall.START) * ri / nr
    aix = np.searchsorted(list(map(float, anchors)), lower, side="right") - 1
    used, inverse = np.unique(aix, return_inverse=True)
    tails = {
        k: w.wall.choice([w.jets.tail_table(a, anchors[i])[k] for i in used], inverse)
        for k in ((1, 2), (2, 4), (0, 0))
    }
    rows = bank(a, nx, ny)
    data = w.symbols(ri, ti, nr, nt, nx, ny)
    prep = prepare(rows, data)
    idx = np.arange(len(ri))
    lo = np.zeros(len(idx))
    hi = np.ones(len(idx))
    passed = np.ones(len(idx), bool)
    for depth in range(11):
        if not len(idx):
            break
        divide = []
        for start in range(0, len(idx), 128):
            sl = slice(start, start + 128)
            ii = idx[sl]
            m = (lo[sl] + hi[sl]) * 0.5
            row, co, center = witness(prep, ii, m)
            good = endpoint(rows, data, tails, ii, row, co, center, lo[sl]) & endpoint(
                rows, data, tails, ii, row, co, center, hi[sl]
            )
            bad = np.flatnonzero(~good)
            if not len(bad):
                continue
            middle = endpoint(
                rows, data, tails, ii[bad], row[bad], co[bad], center[bad], m[bad]
            )
            # The proxy omits all tail costs and interval widths. Near an
            # exchange of best proxy rows a lower-ranked choice can certify
            # an interval that the leading row misses even at its midpoint.
            retry = bad[~middle] if depth < 10 else bad
            to_split = list(bad[middle]) if depth < 10 else []
            rank_limit = (
                7
                if nr >= 64 << 8 and (a > F(219, 100) or (nx in (-0.5, -0.5625) and ny))
                else 1
            )
            for rank in range(1, min(rank_limit, len(rows[0].re.lo))):
                if not len(retry):
                    break
                alt, co2, center2 = witness(prep, ii[retry], m[retry], rank)
                closed = endpoint(
                    rows, data, tails, ii[retry], alt, co2, center2, lo[sl][retry]
                ) & endpoint(
                    rows, data, tails, ii[retry], alt, co2, center2, hi[sl][retry]
                )
                remaining = np.flatnonzero(~closed)
                if depth < 10 and len(remaining):
                    midpass = endpoint(
                        rows,
                        data,
                        tails,
                        ii[retry[remaining]],
                        alt[remaining],
                        co2[remaining],
                        center2[remaining],
                        m[retry[remaining]],
                    )
                    to_split.extend(retry[remaining[midpass]])
                    remaining = remaining[~midpass]
                retry = retry[remaining]
            passed[ii[retry]] = False
            divide.extend(start + np.asarray(to_split, dtype=int))
        v = np.array(divide, dtype=int)
        v = v[passed[idx[v]]]
        m = (lo[v] + hi[v]) * 0.5
        idx = np.repeat(idx[v], 2)
        lo = np.column_stack((lo[v], m)).ravel()
        hi = np.column_stack((m, hi[v])).ravel()
    return passed


def certify_support(a, facet, guards, max_depth=15):
    ordinary = polygon.walls
    nx, ny, cap = facet
    assert F(cap) > 0 and F(cap) ** 2 > F(25, 4) * (F(nx) ** 2 + F(ny) ** 2)
    scalar, _ = ordinary.trace.trace_data(
        a, ordinary.jets.LAM, radius=F(5, 2), order=ordinary.wall.ORDER
    )
    nr, nt = 64, 128
    ri, ti = np.indices((nr, nt)).reshape(2, -1)
    if not ny:
        selected = ti >= nt // 2
        ri, ti = ri[selected], ti[selected]
    extra = polygon.extra_weights(tuple(map(F, facet)))
    for depth in range(max_depth):
        keep = ordinary.wall.geometry(ri, ti, nr, nt, nx, ny).hi >= cap
        for gx, gy, h in guards:
            keep &= ordinary.wall.geometry(ri, ti, nr, nt, gx, gy).lo < h
        ri, ti = ri[keep], ti[keep]
        assert len(ri) <= 1_000_000
        remain = []
        for j in range(0, len(ri), 512):
            rr, tt = ri[j : j + 512], ti[j : j + 512]
            ix = np.flatnonzero(
                ~ordinary.jets.certify_boxes(a, scalar, facet, rr, tt, nr, nt)
            )
            if len(ix) and depth >= 4:
                ix = ix[
                    ~ordinary.test(a, facet, rr[ix], tt[ix], nr, nt, "square", extra)
                ]
            if len(ix) and depth >= 7:
                ix = ix[~excludes(a, facet, rr[ix], tt[ix], nr, nt)]
            remain.extend(j + ix)
        print(
            f"support {facet} level {depth}, {len(ri)} boxes, {len(remain)} unresolved",
            flush=True,
        )
        if not remain:
            return
        ri = 2 * np.repeat(ri[remain], 4) + np.tile([0, 0, 1, 1], len(remain))
        ti = 2 * np.repeat(ti[remain], 4) + np.tile([0, 1, 0, 1], len(remain))
        nr *= 2
        nt *= 2
    raise ValueError("unresolved supporting contacts")


def certify_row(a, index, strip=None):
    facet = tuple(map(polygon.dyadic, polygon.FACETS[index]))
    cuts = polygon.strip_guards(index)
    strips = range(len(cuts)) if strip is None else [strip]
    for s in strips:
        if not 0 <= s < len(cuts):
            raise ValueError("strip outside this face")
        print(f"Face {index}, strip {s} of {len(cuts)}", flush=True)
        guards = polygon.OUTER + polygon.cone_edges(index) + cuts[s]
        if index == 17 and s == 6:
            # This entire strip was checked at 2.195, including in the
            # mixed-radius 2.19 replay. A smaller native disk lies in it.
            reporting = max(a, F(439, 200))
            saved = polygon.RADIUS
            try:
                polygon.RADIUS = reporting
                for j in range(16):
                    lo = F(21, 4) + F(j, 64)
                    hi = lo + F(1, 64)
                    nested = [
                        (-1, 0, polygon.dyadic(-lo + polygon.PAD)),
                        (1, 0, polygon.dyadic(hi + polygon.PAD)),
                    ]
                    print(
                        f"Substrip {j} of 16 at native radius {reporting}", flush=True
                    )
                    certify_support(reporting, facet, guards + nested)
            finally:
                polygon.RADIUS = saved
        else:
            certify_support(a, facet, guards)


def certify_trim(a):
    guards = [
        tuple(map(polygon.dyadic, r)) for r in polygon.grid.reflected(polygon.FACETS)
    ]
    certify_support(a, tuple(map(polygon.dyadic, polygon.TRIM)), guards)


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--radius", type=F, default=F(439, 200))
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--row", type=int, choices=range(len(polygon.FACETS)))
    modes.add_argument("--trim", action="store_true")
    modes.add_argument("--spectrum", action="store_true")
    parser.add_argument("--strip", type=int)
    args = parser.parse_args()
    if args.strip is not None and args.row is None:
        parser.error("--strip requires --row")
    if not F(218, 100) <= args.radius <= F(227, 100):
        parser.error("the coarse enclosure here requires 2.18 <= radius <= 2.27")
    polygon.RADIUS = args.radius  # Used only to propose additional dual weights.
    w.wall.verify_constants()
    if args.spectrum:
        polygon.certify_spectrum()
    elif args.trim:
        certify_trim(args.radius)
    elif args.row is not None:
        certify_row(args.radius, args.row, args.strip)
    else:
        for i in range(len(polygon.FACETS)):
            certify_row(args.radius, i)
        certify_trim(args.radius)
        polygon.certify_spectrum()
        print(
            f"Certified one-wave native-disk uniqueness for kR <= {args.radius}.",
            flush=True,
        )
