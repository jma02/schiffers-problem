"""Keep the monopole rank-one constraint throughout a curved contact test."""

import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache, partial
from importlib import import_module
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
roof = import_module("223-curved-refinement")
old, jet = roof.old, roof.jet
Iv, Cx = jet.Iv, jet.Cx
w = jet.w
A = F(56, 25)
TARGET = F(141, 64)
MARGIN = 1 / 64
CENTER = complex(-1.125, -0.375)
ROWS = (
    (85, 154, 327),
    (87, 142, 115),
    (92, 152, 107),
    (95, 123, 122),
    (96, 102, 96),
    (96, 166, 96),
    (96, 166, 144),
    (116, 193, 120),
    (160, 102, 192),
    (160, 166, 48),
    (169, 62, 130),
    (384, 32, 144),
)
EXTRA = [
    [116, 193, 120],
    [87, 142, 115],
    [90, 149, 107],
    [114, 190, 120],
    [82, 131, 113],
    [102, 172, 111],
    [108, 177, 119],
    [92, 152, 107],
    [85, 154, 327],
    [118, 159, 119],
    [94, 133, 104],
    [95, 123, 122],
]


def setup():
    global w
    roof.configure()
    roof.set_graph_region(False)
    old.graph = roof.reference_graph
    old.A = A
    w = jet.w
    w.wall.verify_constants()


@lru_cache(maxsize=20)
def bank_for(i, compact=False):
    pars = {tuple(z) for j in (i - 1, i, i + 1) for z in roof.WEIGHTS.get(str(j), ())}
    pars.update(
        (32 * l, e, 16 * k)
        for l in (3, 5, 8, 12)
        for e in (32, 102, 166)
        for k in (3, 6, 9, 12)
    )
    pars.update(tuple(z) for z in EXTRA)
    _, _, s, _, _, _ = old.panel(i)
    base = roof.lib.BASE_BANK(A, float(-s), 1)
    return roof.lib.augment(
        A, tuple(v[:0] for v in base), ROWS if compact else sorted(pars)
    )


def form(bank, data, tails, idx, row, coef, center, rho):
    """Interval real quadratic form on the three monopole coordinates (208)."""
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
    # Move every row to the same physical center, rotated into its own phase.
    cx, cy = center.re, center.im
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
    return [mass[0][0], mass[1][0], mass[2][0], mass[1][1], mass[2][1], mass[2][2]]


def all_duals(pre, spatial, rho):
    gram, Z, _ = pre
    transfer = np.zeros((6, 8))
    transfer[:4, :4] = np.eye(4)
    transfer[4, 4] = transfer[5, 5] = 1 - rho
    transfer[4, 6] = transfer[5, 7] = -rho
    z = transfer @ Z[spatial]
    cond = transfer @ gram[spatial] @ transfer.T
    ii = np.arange(6)
    cond[:, ii, ii] += 1e-13 * np.max(cond[:, ii, ii], axis=1, keepdims=True)
    co = np.linalg.solve(cond, z)
    return co[:, ::2] - 1j * co[:, 1::2]


def physical(mass, ph):
    # Transform z_rot = conj(ph)*(b_0 - CENTER) to common physical axes.
    a, b, c, d, e, f = mass
    u, v = ph.re, ph.im
    return (
        a,
        b * u - c * v,
        b * v + c * u,
        d * u.sqr() - 2 * e * u * v + f * v.sqr(),
        (d - f) * u * v + e * (u.sqr() - v.sqr()),
        d * v.sqr() + 2 * e * u * v + f * u.sqr(),
    )


def stack(mats):
    return [
        Iv(np.stack([h[j].lo for h in mats]), np.stack([h[j].hi for h in mats]))
        for j in range(6)
    ]


def halves(net, axis):
    # Each stored number is a lower endpoint. De Casteljau subdivision only
    # takes convex combinations, so no upper endpoints are needed here.
    a, b, c = np.moveaxis(net, axis, 0)

    def midpoint(x, y):
        return np.nextafter((x + y) * 0.5, -np.inf)

    ab, bc = midpoint(a, b), midpoint(b, c)
    center = midpoint(ab, bc)
    return np.stack([a, ab, center], axis=axis), np.stack([center, bc, c], axis=axis)


def projective(mats, depth=8):
    # In chart j divide by the signed coordinate of largest absolute value.
    # The remaining two coordinates belong to the full square [-1,1]^2.
    # The Bernstein ordinates of x and x² on [-1,1] have signs E and D.
    E = np.array([-1.0, 0.0, 1.0])
    D = np.array([1.0, -1.0, 1.0])
    count = 0
    for keys in ((0, 1, 2, 3, 4, 5), (3, 1, 4, 0, 2, 5), (5, 2, 4, 0, 1, 3)):
        a, b, c, d, e, f = [mats[k][:, :, None, None] for k in keys]
        root = (
            a
            + 2 * b * E[:, None]
            + 2 * c * E[None, :]
            + d * D[:, None]
            + 2 * e * (E[:, None] * E[None, :])
            + f * D[None, :]
        )
        nets = root.lo[None]
        for level in range(depth + 1):
            count += len(nets)
            good = nets.min(axis=(1, 3, 4)).max(axis=1) > 3 * MARGIN
            if good.all():
                break
            if level == depth:
                return False, count
            rest = nets[~good]
            if np.any(rest[:, :, :, ::2, ::2].min(axis=1).max(axis=1) <= 3 * MARGIN):
                return False, count
            left, right = halves(rest, 3)
            nets = np.concatenate([*halves(left, 4), *halves(right, 4)])
    return True, count


def physical_endpoint(bank, data, tails, indices, rows, weights, center, rho):
    rotated = form(
        bank, data, tails, indices, rows, weights, center, np.full(len(rows), rho)
    )
    return physical(rotated, bank[0])


def test(i, ri, ti, nr, nt):
    bank = bank_for(i, True)
    data, normals = old.data_at(i, ri, ti, nr, nt, True)
    tails = old.tails(w, ri, nr, True)
    pre = jet.prepare(bank, data)
    rmin = old.panel(i)[-1]
    total = 0
    intervals = 0
    row = np.arange(len(bank[0].re.lo))
    center = w.jets.conj(bank[0]) * w.boxed(np.array(CENTER))
    for k in range(len(ri)):
        idx = np.full(len(row), k)
        raw = (*data[-1][:-2], normals[idx], 1)
        now = (*data[:-1], raw)
        work = [(rmin, 1.0, 0)]
        while work:
            lo, hi, depth = work.pop()
            mid = (lo + hi) / 2
            co = all_duals(pre, k, mid)
            co[:, :, 0] += (
                co[:, :, 1] * center.re.mid()[:, None]
                + co[:, :, 2] * center.im.mid()[:, None]
            )
            endpoint = partial(
                physical_endpoint, bank, now, tails, idx, row, co, center
            )

            passed, n = projective(stack([endpoint(lo), endpoint(hi)]), depth=6)
            total += n
            if passed:
                intervals += 1
                continue
            middle, work_nodes = projective(stack([endpoint(mid)]), depth=6)
            total += work_nodes
            if depth >= 8 or not middle:
                return False, total, intervals, (k, lo, hi)
            work.extend([(lo, mid, depth + 1), (mid, hi, depth + 1)])
    return True, total, intervals, None


def start(logr, neighbors):
    import math

    setup()
    i = np.searchsorted(old.CUTS, TARGET, side="right") - 1
    x = TARGET
    y = old.graph(x)[0]
    nr = 1 << logr
    nt = nr * 2
    ir = int((math.hypot(float(x), float(y)) - 2.5) * nr / 29.5)
    it = int((math.atan2(float(y), float(x)) / math.pi + 1) * nt / 2)
    # Point location uses exact radii and outward trigonometric enclosures.
    lower = F(5, 2) + F(59 * ir, 2 * nr)
    upper = F(5, 2) + F(59 * (ir + 1), 2 * nr)
    assert lower**2 < x * x + y * y < upper**2
    for j, left in ((it, True), (it + 1, False)):
        sn, cs = w.wall.trig(w.wall.PI * jet.const(F(2 * j, nt) - 1))
        dot = cs * jet.const(x) + sn * jet.const(y)
        cross = cs * jet.const(y) - sn * jet.const(x)
        assert dot.lo > 0 and (cross.lo > 0 if left else cross.hi < 0)
    ri, ti = np.meshgrid(
        np.arange(ir - neighbors, ir + neighbors + 1),
        np.arange(it - neighbors, it + neighbors + 1),
        indexing="ij",
    )
    ri, ti = ri.ravel(), ti.ravel()
    xx = w.wall.geometry(ri, ti, nr, nt, 1, 0)
    assert np.all(xx.lo > jet.const(old.CUTS[i]).hi) and np.all(
        xx.hi < jet.const(old.CUTS[i + 1]).lo
    )
    print(
        f"Panel {i}, anchor ({x}, {y}), polar box indices {ir}, {it} at radial depth {logr}.",
        flush=True,
    )
    print(
        f"{len(ri)} spatial boxes, {len(ROWS)} native energy rows, lower Rayleigh margin {MARGIN}.",
        flush=True,
    )
    passed, nodes, intervals, residual = test(i, ri, ti, nr, nt)
    assert passed, f"Unresolved spatial index and curvature interval {residual}"
    print(
        f"Certified {intervals} spatial and curvature subboxes after testing {nodes} projective chart boxes."
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, default=14)
    parser.add_argument("--neighbors", type=int, default=3)
    args = parser.parse_args()
    assert 0 <= args.neighbors and 1 <= args.depth <= 24
    start(args.depth, args.neighbors)
