"""Floating-point boundary screen for sign-dependent rigid copies of the 2.18 polygon."""

import sys
from argparse import ArgumentParser
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

import numpy as np
from scipy.special import hankel1, jv, yv

sys.path.insert(0, str(Path(__file__).resolve().parent))
p = import_module("204-face-cones")
funcs = import_module("208-conditional-monopole")
find = import_module("177-fitted-grid").polygon_vertices
n = np.arange(17)
cap = yv(n, 2.2) / jv(n, 2.2)
gammas = np.linspace(0, 1, 17)
prows = [*p.FACETS, p.TRIM]
verts = find(p.grid.reflected(prows))


def bank(face):
    nx, ny, _ = map(float, prows[face])
    b = funcs.bank(F(11, 5), nx, ny)
    s = cap[0]
    eta = -b[8].mid()
    source = [
        (l, h, np.angle(v) * (-16 / np.pi))
        for l, h, v in zip(b[6].mid() + (1 + eta) * s, eta, funcs.mid(b[0]))
    ]
    # Add deterministic candidate grid focused on the near-resonant low curvature cases.
    if ny:
        k0 = 7.5 if nx >= 0 else 6.75
        source.extend(
            (l, eta, k)
            for l in (4, 4.25, 4.5, 4.75, 5, 5.25, 5.5, 6, 7)
            for eta in (0.1875, 0.25, 0.3125, 0.375, 0.4375)
            for k in (k0 - 1, k0, k0 + 1)
        )
    else:
        source.extend(
            (l, eta, k)
            for l in (5, 5.5, 5.75, 6, 6.25, 7, 10, 24)
            for eta in (0.5, 0.625, 0.75, 0.875)
            for k in ([6.875, 7.25, 7.625] if nx > 0 else [-2.75, -2.25, -1.75])
        )
    # Rounded witnesses for the lowest sampled Schur complements of the rigid copy.
    extra = {
        7: (4.82421875, 0.32421875, 5.22265625),
        17: (4.87109375, 0.3828125, 5.796875),
        18: (4.33984375, 0.2265625, 8.546875),
    }
    if face in extra:
        source.append(extra[face])
    return np.array(source)


def measurement(x, y, nx, ny, rho):
    x, y, rho = np.broadcast_arrays(x, y, rho)
    r = np.hypot(x, y)
    theta = np.arctan2(y, x)

    def hh(n):
        return hankel1(n, r[:, None]) * np.exp(1j * n * theta[:, None])

    def f(n):
        c, d = (ny - 1j * nx) / 2, (-ny - 1j * nx) / 2
        u, v = (nx + 1j * ny) / 2, (-nx + 1j * ny) / 2
        r = rho[:, None]
        return np.stack(
            [
                hh(n),
                c * hh(n - 1) + d * hh(n + 1),
                (1 - r) * (c * c * hh(n - 2) + 2 * c * d * hh(n) + d * d * hh(n + 2))
                - r * (u * hh(n - 1) + v * hh(n + 1)),
            ],
            axis=1,
        )

    a, z = f(n), f(-n) * np.where(n % 2, -1.0, 1.0)
    C, S = (a + z) / 2, (a - z) / (2j)
    inc = np.exp(1j * x[:, None]) * np.stack(
        [
            np.ones_like(x),
            1j * ny * np.ones_like(x),
            -(1 - rho) * ny**2 - 1j * rho * nx,
        ],
        axis=1,
    )
    return C, S, inc


def evaluate(face, x, y, sign, rho, normal=None):
    nx, ny, _ = map(float, prows[face])
    nx, ny = normal if normal else (nx, ny)
    C, S, p = measurement(x, y, nx, ny, rho)
    B = len(x)
    maxima = np.full(B, -np.inf)
    for l, h, k in bank(face):
        ph = np.exp(1j * np.pi * k / 16)
        A = ph * (1j) ** n
        ax = l - cap * (1 + h)
        ay = l - cap * (1 - h)
        dl = ax * ay - h * h
        U, V, Z, T = ay[1:] / dl[1:], h / dl[1:], ax[1:] / dl[1:], h / ax[1:]
        t = np.sqrt(2 / ax[1:])
        u = np.sqrt(2 * Z)
        lx = (l * A.real - (1 + h) * A.imag) / 2
        ly = (l * A.imag + (1 - h) * A.real) / 2
        lx1, ly1 = lx[1:], ly[1:]
        mx = -(U * lx1 + V * ly1)
        my = -(V * lx1 + Z * ly1)
        mu = 2 * (mx + 1j * my) * ph.conjugate()
        M0 = np.array([[ax[0], -h], [-h, ay[0]]])
        budget = -2 * (lx1 @ mx + ly1 @ my)
        # Sign +1 means Im d <=0; add 2 gamma Im d using gamma>=0.
        u0, v0 = -ph.imag, ph.real
        mz = -(U[0] * u0 + V[0] * v0)
        mw = -(V[0] * u0 + Z[0] * v0)
        dz = (mz + 1j * mw) * ph.conjugate()
        penalty = -(mz * u0 + mw * v0) * 0.5
        mean = p + C[:, :, 1:] @ mu
        val = np.stack(
            [
                mean,
                C[:, :, 0] * ph.conjugate(),
                1j * C[:, :, 0] * ph.conjugate(),
                S[:, :, 1] * dz * sign[:, None],
            ],
            axis=2,
        )
        Y = np.concatenate([val.real, val.imag], axis=1)

        def transform(tau, ph, t, T, u):
            F = np.concatenate([tau, -1j * tau], axis=1) * ph.conjugate()
            return np.concatenate([F.real * t, (T * F.real - F.imag) * u], axis=2)

        Apos = np.concatenate(
            [transform(C[:, :, 1:], ph, t, T, u), transform(S[:, :, 1:], ph, t, T, u)],
            axis=2,
        )
        Q = Y.transpose(0, 2, 1) @ np.linalg.solve(Apos @ Apos.transpose(0, 2, 1), Y)
        Q[:, 0, 0] -= budget
        Q[:, 0, 1] += lx[0]
        Q[:, 1, 0] += lx[0]
        Q[:, 0, 2] += ly[0]
        Q[:, 2, 0] += ly[0]
        Q[:, 1:3, 1:3] += M0
        Q[:, 3, 3] -= penalty
        E = Q[:, 1:3, 1:3]
        good = (E[:, 0, 0] > 0) & (np.linalg.det(E) > 0)
        if not np.any(good):
            continue
        R = Q[:, [0, 3], :][:, :, [0, 3]] - Q[:, [0, 3], 1:3] @ np.linalg.solve(
            E, Q[:, 1:3, [0, 3]]
        )
        # At fixed gamma, positivity requires R00+2 gamma R03+gamma^2 R33>0.
        dlt = R[:, 1, 1]
        gam = np.clip(np.divide(-R[:, 1, 0], np.minimum(dlt, -1e-20)), 0, 1000)
        cost = R[:, 0, 0] + gam * (2 * R[:, 1, 0] + gam * dlt)
        maxima[good] = np.maximum(maxima[good], cost[good])
    return maxima


def translation(face):
    r = prows[face]
    ends = [
        np.array(list(map(float, v)))
        for v in verts
        if r[0] * v[0] + r[1] * v[1] == r[2]
    ]
    if len(ends) < 2:
        return
    slopes = [0, 1 / 128, 1 / 64, 3 / 128, 1 / 32]
    ranges = np.linspace(0, 1, 9)
    x, y = np.stack([ends[0] + v * (ends[-1] - ends[0]) for v in ranges]).T
    P = []
    for move in slopes:
        if r[1] == 0:
            # Reflection reorients the sign for negative y. Both y signs are included along this face.
            points = [
                (xx, abs(yy + move), -1 if yy + move >= 0 else 1)
                for xx, yy in zip(x, y)
            ]
        else:
            points = [(xx, yy + s * move, -s) for s in (1, -1) for xx, yy in zip(x, y)]
        P.extend((move, xx, yy, sign, q) for xx, yy, sign in points for q in gammas)
    P = np.array(P)
    val = np.concatenate(
        [evaluate(face, *z[:, 1:].T) for z in np.array_split(P, (len(P) + 399) // 400)]
    )
    for move in slopes:
        ids = np.flatnonzero(P[:, 0] == move)
        k = ids[val[ids].argmin()]
        q = P[k]
        print(
            face,
            move,
            round(val[k], 6),
            round(q[1], 5),
            round(q[2], 5),
            int(q[3]),
            q[4],
            "nonpositive",
            sum(val[ids] <= 0),
            len(ids),
            flush=True,
        )


def rotation(face):
    row = prows[face]
    ends = [
        np.array(list(map(float, v)))
        for v in verts
        if row[0] * v[0] + row[1] * v[1] == row[2]
    ]
    if len(ends) < 2:
        return
    nx, ny = map(float, row[:2])
    pos = np.stack([ends[0] + s * (ends[-1] - ends[0]) for s in np.linspace(0, 1, 9)])
    for alpha, move in [
        (F(1, 512), F(1, 64)),
        (F(1, 256), F(1, 64)),
        (F(1, 512), F(5, 256)),
    ]:
        sn = float(2 * alpha / (1 + alpha**2))
        cs = float((1 - alpha**2) / (1 + alpha**2))
        vals = []
        for sign in (1, -1) if ny else (1,):
            vx, vy = nx * cs - sign * ny * sn, nx * sn + sign * ny * cs
            x, y = pos.T
            xx = x * cs - sign * y * sn
            yy = x * sn + sign * y * cs + float(move)
            X, Y, G = np.broadcast_arrays(xx[:, None], yy[:, None], gammas[None, :])
            S = -np.ones_like(X)
            score = evaluate(face, X.ravel(), Y.ravel(), S.ravel(), G.ravel(), (vx, vy))
            vals.extend(
                zip(score, np.full(len(score), sign), X.ravel(), Y.ravel(), G.ravel())
            )
        worst = min(vals)
        print(
            face,
            str(alpha),
            str(move),
            *(round(i, 6) for i in worst),
            "nonpositive",
            sum(x[0] <= 0 for x in vals),
            len(vals),
            flush=True,
        )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--face", type=int, choices=range(len(prows)))
    parser.add_argument(
        "--rotate",
        action="store_true",
        help="also screen three rotated and translated polygons",
    )
    opts = parser.parse_args()
    for face in range(len(prows)) if opts.face is None else [opts.face]:
        translation(face)
        if opts.rotate:
            rotation(face)
