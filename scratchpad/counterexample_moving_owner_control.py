"""Translate, rotate and dilate separated native sound-soft obstacles.

Optional per-owner Fourier shape directions can supplement rigid motions. A fresh
combined-layer solution in audit mode tests the physical single incident wave.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import lu_factor, lu_solve, svd
from scipy.special import hankel1, jv

import counterexample_combined_layer_check as combined

import counterexample_peripheral_band_audit as audit
import counterexample_peripheral_shapes as p
from counterexample_combined_layer_check import Boundary, candidate_geometry, grid
from counterexample_ring_doublet import FIRST_DIPOLE
from counterexample_peripheral_single_layer import single
from counterexample_peripheral_mode_null import Constraints


def circular_seed(count):
    import counterexample_ring_doublet as ring

    # The frequency is slightly detuned from the second radial dipole peak.
    k = {17: 15.15242348805328, 19: 14.949291954949336}[count]
    alpha = 0.38 * np.pi / count
    ring.set_count(count)
    model = ring.DiskRing(0.8, 36, k)
    model.illuminate(alpha)
    c = model.center_coefficients(44)
    pair = np.array([1, -1])
    guard = c[pair + 44] * jv(pair, 1.84)
    t = grid(167, 0.43)
    radius, _ = ring.best_radial_trace(k, c, t)
    wall = np.linalg.lstsq(p.wall_basis(t, 18), k * radius - FIRST_DIPOLE, rcond=None)[
        0
    ]
    return dict(
        family="moving-ring",
        limit=0.2,
        degree=10,
        outer=np.zeros((count, 21)).tolist(),
        fill=0.8,
        wavenumber=k,
        incidence=alpha,
        wall=wall.tolist(),
        mode_guard=[guard.real.tolist(), guard.imag.tolist()],
    )


def physical_geometry(record, n, offset):
    if record.get("family") == "moving-ring":
        count = len(record["outer"])
        k, alpha = record["wavenumber"], record["incidence"]
        centers = np.exp(1j * grid(count))
        t = grid(n, offset)
        bound = record["limit"]
        radius = record["fill"] * np.sin(np.pi / count)
        coef = np.array(record["outer"])
        series = coef @ p.polar_basis(t, record["degree"]).T
        rs = radius * (1 + bound * np.tanh(series / bound))
        bodies = [Boundary(c + r * np.exp(1j * t)) for c, r in zip(centers, rs)]
        w = np.array(record["wall"])

        def insert(theta):
            return (
                np.exp(1j * theta)
                * (FIRST_DIPOLE + p.wall_basis(theta, (len(w) - 1) // 2) @ w)
                / k
            )
    else:
        bodies, insert, k, alpha = candidate_geometry(record, n, offset)
    motions = np.array(record.get("motions", np.zeros((len(bodies), 4))))
    centers = np.exp(1j * grid(len(bodies)))
    curves = [
        Boundary(c + dx + 1j * dy + np.exp(s + 1j * turn) * (b.points - c))
        for c, b, (dx, dy, turn, s) in zip(centers, bodies, motions)
    ]
    return curves, insert, k, alpha


class Moving:
    def __init__(self, record, n, degree, offset=0.371):
        self.record = record
        self.owner_n = n
        self.degree = degree
        self.shape = np.array(record["outer"])
        self.width = 4 + max(2 * degree + 1, 0)
        self.count = len(self.shape)
        self.outer = self.count * self.width
        self.adapt_sources = False
        self.motion = np.array(record.get("motions", np.zeros((self.count, 4))))
        self.t = grid(n, offset)
        self.rad = np.exp(1j * self.t)
        self.basis = p.polar_basis(self.t, record["degree"])
        self.increment = self.basis[:, : self.width - 4]
        self.centers = np.exp(1j * grid(self.count))
        self.a = record.get("fill", 0.8) * np.sin(np.pi / self.count)
        self.sources = self.centers
        self.m = np.arange(-37, 38)
        self.ix = np.array([1, -1]) + 37
        self.guard_t = grid(111, 0.53)
        self.k = record.get("wavenumber", 12.092744389588)
        self.alpha = record.get("incidence", 0.38 * np.pi / self.count)
        self.poles = np.array([0.60, 0.62j])
        self.last = None
        a = np.array(record["mode_guard"])
        self.reference_guard = a[0] + 1j * a[1]

    def states(self, x):
        a = x.reshape(self.count, self.width)
        motions = self.motion + a[:, :4] * [self.a, self.a, 1, 1]
        shape = self.shape.copy()
        shape[:, : self.width - 4] += a[:, 4:]
        return motions, shape

    def evaluate(self, x):
        if self.last is not None and np.array_equal(self.last, x):
            return
        self.last = x.copy()
        n = self.owner_n
        k = self.k
        m = self.m
        bound = self.record["limit"]
        motion, shape = self.states(x)
        center = self.centers + motion[:, 0] + 1j * motion[:, 1]
        orient = np.exp(motion[:, 3, None] + 1j * motion[:, 2, None]) * self.rad
        sat = np.tanh((shape @ self.basis.T) / bound)
        rel = self.a * (1 + bound * sat) * orient
        curves = [Boundary(v) for v in center[:, None] + rel]
        pts = np.concatenate([b.points for b in curves])
        w = np.concatenate([b.weight for b in curves])
        normals = np.array([b.normal for b in curves])
        self.sources = pts
        S = np.block([[single(b.points, c, k, b is c) for c in curves] for b in curves])
        P = (0.25j * w) * (
            hankel1(m, k * abs(pts)[:, None]) * np.exp(-1j * m * np.angle(pts)[:, None])
        ).T
        aux = hankel1(0, k * abs(pts[:, None] - self.poles))
        D = hankel1(m[:, None], k * abs(self.poles)) * np.exp(
            -1j * m[:, None] * np.angle(self.poles)
        )
        U0 = (1j**m) * np.exp(-1j * m * self.alpha)
        G = jv(np.array([1, -1]), 1.84)
        ground = G[:, None] * P[self.ix]
        au = G[:, None] * D[self.ix]
        H = lu_factor(np.block([[S, aux], [ground, au]]))
        plane = np.exp(1j * k * (pts * np.exp(-1j * self.alpha)).real)
        ans = lu_solve(H, np.r_[-plane, self.reference_guard - G * U0[self.ix]])
        q = ans[:-2].reshape(self.count, n)
        self.loads = ans[-2:]
        self.central = U0 + P @ q.ravel() + D @ self.loads
        rhs = np.zeros((len(pts) + 2, self.outer), complex)
        for i in range(self.count):
            rot = rel[i]
            norm = normals[i].conj()
            velocities = [np.full(n, self.a), np.full(n, 1j * self.a), 1j * rot, rot]
            vv = np.column_stack(velocities)
            deform = self.a * (1 - sat[i] ** 2) * orient[i]
            vv = np.column_stack((vv, deform[:, None] * self.increment))
            rhs[i * n : (i + 1) * n, i * self.width : (i + 1) * self.width] = (
                q[i, :, None] * (vv * norm[:, None]).real
            )
        der = lu_solve(H, rhs)
        self.load_jac = np.vstack((der[-2:].real, der[-2:].imag))
        self.central_derivative = P @ der[:-2] + D @ der[-2:]
        # Separate each pair by its center-line projection. This remains a
        # valid certificate for nonconvex owners after angular interpolation.
        distances = []
        for j in range(self.count):
            for i in range(j):
                axis = (center[j] - center[i]) / abs(center[j] - center[i])
                distances.append(
                    (curves[j].points * axis.conjugate()).real.min()
                    - (curves[i].points * axis.conjugate()).real.max()
                )
        self.separation = min(distances)
        self.envelope = abs(rel).max()
        self.guard = (
            np.exp(1j * self.guard_t[:, None] * m) * jv(m, 1.84)
        ) @ self.central


def right_step(j, b):
    scale = np.linalg.norm(j, axis=1)
    u, s, v = svd(j / scale[:, None], full_matrices=False)
    return v.T @ ((u.T @ (b / scale)) / s), s[-1] / s[0]


def solve(a):
    rec = json.loads(a.input.read_text())[0]
    M = Moving(rec, a.nodes, a.shape_degree)
    wall = np.array(rec["wall"])
    d = (len(wall) - 1) // 2
    if d != 18:
        wall = np.r_[wall[:19], wall[1 + d : 1 + d + 18]]
    modes = list(range(1, a.low + 1))
    modes += [26] if (a.target26 or a.polish26) and a.low < 26 else []
    C = Constraints(M, wall, modes, weighted=True)
    x = np.zeros(M.outer)
    C.evaluate(x)
    # High-order rows are very weak. Relative row scaling keeps them visible.
    rows = np.arange(len(C.F))
    low = rows[:-2] if a.target26 else rows

    def retract(x, iterations):
        for _ in range(iterations):
            C.evaluate(x)
            dl, cond = right_step(C.J[low], -C.F[low])
            if max(abs(dl)) > 0.08:
                return None
            if max(abs(dl)) < a.coordinate_tol or (
                max(abs(C.F[low][4:])) < 2e-14 and max(abs(C.F[:4])) < 3e-12
            ):
                break
            x = x + dl
        C.evaluate(x)
        return x

    def save(x, tau):
        C.evaluate(x)
        motions, shape = M.states(x)
        r = dict(rec)
        w = np.linalg.lstsq(p.wall_basis(C.t, 30), C.kr - p.FIRST_DIPOLE, rcond=None)[0]
        r.update(
            family="moving-ring",
            fill=float(rec.get("fill", 0.8)),
            wavenumber=M.k,
            incidence=M.alpha,
            motions=motions.tolist(),
            outer=shape.tolist(),
            wall=w.tolist(),
            joint26_fraction=tau,
        )
        a.output.write_text(json.dumps([r], indent=2) + "\n")

    if a.diagnose:
        for deg in [-1, 0, 1, 2, 4, 8, 14]:
            if deg > a.shape_degree:
                continue
            mask = np.tile(np.arange(M.width) < 4 + max(2 * deg + 1, 0), M.count)
            j = C.J[:, mask]
            dx, cond = right_step(j, -C.F)
            print(
                "degree, ncols, full-step max, SVD ratio",
                deg,
                mask.sum(),
                max(abs(dx)),
                cond,
                flush=True,
            )
        return
    if a.low_homotopy:
        initial = C.F.copy()
        fraction = 0
        step = a.step
        while fraction < a.max_tau - 1e-9 and step > 1e-5:
            want = min(a.max_tau, fraction + step)
            target = (1 - want) * initial
            z = x.copy()
            for iteration in range(12):
                C.evaluate(z)
                diff = C.F - target
                if iteration and max(abs(diff)) < a.low_tol:
                    break
                dz, cond = right_step(C.J, -diff)
                if max(abs(dz)) > 0.045:
                    break
                z += dz
            C.evaluate(z)
            if max(abs(C.F - target)) > a.low_tol or M.separation < 0.002:
                step *= 0.4
                continue
            x = z
            fraction = want
            save(x, 0)
            print(
                "low-band path",
                round(fraction, 7),
                "RMS",
                np.mean(C.perp**2) ** 0.5,
                "guard load",
                max(abs(C.F[:4])),
                "gap",
                M.separation,
                flush=True,
            )
            step = min(0.18, step * 1.5)
        return
    x = retract(x, 12)
    if x is None:
        print("low-band retraction exceeds trust region", flush=True)
        return
    C.evaluate(x)
    if not a.target26:
        save(x, rec.get("joint26_fraction", 0))
        print(
            "polished RMS and target",
            np.mean(C.perp**2) ** 0.5,
            max(abs(C.F[4:])),
            flush=True,
        )
        return
    base = C.F[-2:].copy()
    tau = 0
    increment = a.step
    accepted = 0
    print(
        "initial",
        np.linalg.norm(base),
        np.linalg.norm(C.perp) / np.sqrt(len(C.perp)),
        max(abs(C.F[:4])),
        M.separation,
        flush=True,
    )
    while tau < a.max_tau - 5e-6 and increment > 2e-6 and accepted < a.steps:
        want = min(tau + increment, a.max_tau)
        target = base * (1 - want)
        y = x.copy()
        for it in range(8):
            C.evaluate(y)
            err = C.F.copy()
            err[-2:] -= target
            dx, cond = right_step(C.J, -err)
            if it and np.linalg.norm(err[-2:]) < max(
                3e-15, np.linalg.norm(base) * abs(want - tau) * 0.02
            ):
                break
            if max(abs(dx)) > 0.035:
                break
            yn = retract(y + dx, 5)
            if yn is None:
                break
            y = yn
        C.evaluate(y)
        if (
            np.linalg.norm(C.F[-2:] - target)
            > max(4e-15, np.linalg.norm(base) * abs(want - tau) * 0.05)
            or M.separation < 0.003
            or max(abs(C.F[:4])) > 1e-8
            or max(abs(C.F[4:-2])) > a.low_tol
        ):
            increment *= 0.45
            continue
        x = y
        tau = want
        accepted += 1
        save(x, tau)
        print(
            "accepted",
            tau,
            "flux26",
            np.linalg.norm(C.F[-2:]),
            "low",
            max(abs(C.F[4:-2])),
            "rms",
            np.mean(C.perp**2) ** 0.5,
            "max coordinate",
            max(abs(x)),
            "gap",
            M.separation,
            "relative SVD",
            cond,
            flush=True,
        )
        increment = min(0.18, increment * (1.5 if it < 5 else 1.1))
    print("terminal", tau, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path, nargs="?")
    cli.add_argument("--make-seed", type=int, choices=(17, 19))
    cli.add_argument("--output", type=Path)
    cli.add_argument("--nodes", type=int, default=148)
    cli.add_argument("--shape-degree", type=int, default=2)
    cli.add_argument("--low", type=int, default=20)
    cli.add_argument("--low-tol", type=float, default=5e-10)
    cli.add_argument("--target26", action="store_true")
    cli.add_argument("--polish26", action="store_true")
    cli.add_argument("--diagnose", action="store_true")
    cli.add_argument("--low-homotopy", action="store_true")
    cli.add_argument("--audit", type=int, nargs="+")
    cli.add_argument("--step", type=float, default=0.06)
    cli.add_argument("--max-tau", type=float, default=1)
    cli.add_argument("--steps", type=int, default=100)
    cli.add_argument("--fit-degree", type=int, default=0)
    cli.add_argument("--far", action="store_true")
    cli.add_argument("--coordinate-tol", type=float, default=3e-9)
    a = cli.parse_args()
    if a.make_seed:
        a.output.write_text(json.dumps([circular_seed(a.make_seed)], indent=2) + "\n")
    elif a.audit:
        audit.candidate_geometry = physical_geometry
        combined.candidate_geometry = physical_geometry
        r = json.loads(a.input.read_text())[0]
        curves, wall, k, alpha = physical_geometry(r, 4096, 0.219)
        motion = np.array(r["motions"])
        centers = np.exp(1j * grid(len(curves))) + motion[:, 0] + 1j * motion[:, 1]
        cc = np.array(r["outer"])
        h = np.arange(1, r["degree"] + 1)
        norm = (np.hypot(cc[:, 1::2], cc[:, 2::2]) * h).sum(axis=1)
        base = r.get("fill", 0.8) * np.sin(np.pi / len(curves))
        L = base * np.exp(motion[:, 3]) * (1 + r["limit"] + norm)
        gaps = []
        for j in range(len(curves)):
            for i in range(j):
                axis = (centers[j] - centers[i]) / abs(centers[j] - centers[i])
                gaps.append(
                    (curves[j].points * axis.conjugate()).real.min()
                    - (curves[i].points * axis.conjugate()).real.max()
                    - np.pi * (L[i] + L[j]) / 4096
                )
        wd = np.array(r["wall"])
        wdeg = (len(wd) - 1) // 2
        wall_outer = (
            FIRST_DIPOLE + wd[0] + sum(np.hypot(wd[1 : 1 + wdeg], wd[1 + wdeg :]))
        ) / k
        insgap = (
            min(abs(centers) - base * np.exp(motion[:, 3]) * (1 + r["limit"]))
            - wall_outer
        )
        print(
            "owner projection gap, insert gap, max center shift/turn/log-scale",
            min(gaps),
            insgap,
            max(abs(motion[:, 0] + 1j * motion[:, 1])),
            max(abs(motion[:, 2])),
            max(abs(motion[:, 3])),
            flush=True,
        )
        for i, n in enumerate(a.audit):
            res = audit.examine(
                r,
                n,
                a.low,
                859 + 2 * i,
                0.291 + 0.141 * i,
                a.fit_degree,
                count_roots=True,
            )
            if a.far:
                print(
                    "independent full patterns and forced difference",
                    combined.comparison(r, n, 2 * n, 0.321 + 0.19 * i),
                    flush=True,
                )
        if a.fit_degree and a.output:
            a.output.write_text(json.dumps([res], indent=2) + "\n")
    else:
        solve(a)
