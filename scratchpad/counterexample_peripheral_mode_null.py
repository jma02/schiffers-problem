"""Null one signed angular harmonic while keeping a physical plane wave and two dipoles."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import svd
from scipy.special import hankel1, jv, jvp
import counterexample_peripheral_shapes as p
from counterexample_resonant_shape_control import Bordered


class Constraints:
    def __init__(self, model, wall, modes, weighted=False):
        self.model = model
        self.weighted = weighted
        self.t = p.grid(144, 0.287)
        self.e = np.exp(1j * self.t[:, None] * np.arange(-37, 38))
        self.mm = m = np.arange(-37, 38)
        src = model.sources
        self.trans = (
            hankel1(m, p.K * abs(src)[:, None])
            * np.exp(-1j * np.angle(src)[:, None] * m)
        ).T
        self.inc = (1j**m) * np.exp(-1j * m * p.ALPHA)
        self.start = p.FIRST_DIPOLE + p.wall_basis(self.t, 18) @ wall
        rows = []
        for mode in modes:
            if mode == 0:
                rows.append(np.ones(len(self.t)))
            else:
                rows.extend((2 * np.cos(mode * self.t), 2 * np.sin(mode * self.t)))
        self.test = np.array(rows) / len(self.t)

    def evaluate(self, x):
        M = self.model
        M.evaluate(x)
        m = self.mm
        if M.adapt_sources:
            src = M.sources
            self.trans = (
                hankel1(m, p.K * abs(src)[:, None])
                * np.exp(-1j * np.angle(src)[:, None] * m)
            ).T
        layer = hasattr(M, "central")
        c = M.central if layer else self.trans @ M.weights + self.inc
        z = self.start.copy()
        g = self.e * c
        for _ in range(7):
            B = jv(m, z[:, None])
            u = np.sum(g * B, axis=1)
            dv = np.sum(g * jvp(m, z[:, None]), axis=1)
            v2 = np.sum(g * jvp(m, z[:, None], n=2), axis=1)
            dx = np.real(dv.conj() * u) / (abs(dv) ** 2 + np.real(v2.conj() * u))
            z -= np.clip(dx, -0.03, 0.03)
            if max(abs(dx)) < 1e-12:
                break
        A = self.e * jv(m, z[:, None])
        v = np.sum(g * jvp(m, z[:, None]), axis=1)
        phase = v / abs(v)
        s = (phase.conj() * (A @ c)).imag
        # At a radial minimum, u is perpendicular to v. Both the phase and
        # minimizing-radius derivatives drop out of the signed first variation.
        dc = M.central_derivative if layer else self.trans @ M.weight_derivatives
        du = A @ dc
        ds = np.imag(phase.conj()[:, None] * du)
        normal = s
        normal_jac = ds
        if self.weighted:
            freq = np.fft.fftfreq(len(z), d=1 / len(z))

            def diff(a):
                factor = 1j * freq if a.ndim == 1 else 1j * freq[:, None]
                return np.fft.ifft(factor * np.fft.fft(a, axis=0), axis=0)

            u = A @ c
            ddv = (self.e * jvp(m, z[:, None], 2)) @ c
            dv = (self.e * jvp(m, z[:, None])) @ dc
            dz = (
                -(np.conj(v)[:, None] * du + np.conj(u)[:, None] * dv).real
                / (abs(v) ** 2 + np.real(u.conj() * ddv))[:, None]
            )
            vtot = dv + ddv[:, None] * dz
            abs_v = abs(v)
            dabs_v = np.real(vtot * phase.conj()[:, None])
            zp = diff(z).real
            dzp = diff(dz).real
            logr = zp / z
            dlogr = (dzp - logr[:, None] * dz) / z[:, None]
            phip = np.imag(diff(v) / v)
            dphip = diff(np.imag(vtot / v[:, None])).real
            metric = z + zp * logr
            dmetric = (1 - logr**2)[:, None] * dz + 2 * logr[:, None] * dzp
            w = metric * abs_v
            dw = dmetric * abs_v[:, None] + metric[:, None] * dabs_v
            t = logr * phip
            dt = dlogr * phip[:, None] + logr[:, None] * dphip
            normal = w * s + t * s * s
            normal_jac = (
                (w + 2 * t * s)[:, None] * ds + s[:, None] * dw + (s * s)[:, None] * dt
            )
        self.F = np.r_[M.loads.real, M.loads.imag, self.test @ normal]
        self.J = np.vstack((M.load_jac[:, : M.outer], self.test @ normal_jac))
        self.perp = s
        self.normal = normal
        self.kr = z
        self.all_signed_derivatives = normal_jac


def run(args):
    p.configure("thirteen")
    p.LIMIT = 0.12
    record = json.loads(Path(args.input).read_text())[args.index]
    d = record["degree"]
    width = d * 2 + 1
    wall = np.array(record["wall"])
    outer = np.array(record["outer"])
    guard = None
    if "mode_guard" in record:
        guard = np.array(record["mode_guard"][0]) + 1j * np.array(
            record["mode_guard"][1]
        )
    for n, ratio in [
        (k, 0.60 if k < 40 else 0.70 if k < 70 else 0.74) for k in args.nodes
    ]:
        M = Bordered(d, n, 64, source_ratio=ratio, owner_offset=0.371)
        C = Constraints(M, wall, args.modes, args.weighted)
        x = np.r_[outer.ravel(), wall]
        M.evaluate(x)
        if guard is None:
            guard = M.reference_guard.copy()
        else:
            M.reference_guard = guard.copy()
            M.last = None
        C.evaluate(x)
        print("initial", n, C.F, flush=True)
        # Six real, smooth directions are selected in the space of mean through
        # quadrupole deformations. Fix their span for each resolution refinement.
        pool = np.tile(np.arange(width), p.COUNT) <= 2 * args.control_degree
        rownorm = np.linalg.norm(C.J[:, pool], axis=1)
        U, S, V = svd(C.J[:, pool] / rownorm[:, None], full_matrices=False)
        dirs = np.zeros((M.outer, len(C.F)))
        dirs[pool] = V.T
        scale = rownorm
        if args.spill > 0:
            D = C.all_signed_derivatives[:, pool]
            W = (D.T @ D) / len(D) + args.spill**2 * np.eye(D.shape[1])
            dirs[pool] = np.linalg.qr(np.linalg.solve(W, C.J[:, pool].T / rownorm))[0]
        print(
            "relative singular extremes",
            S[0],
            S[-1],
            "linear solution max coefficient",
            max(
                abs(
                    dirs
                    @ np.linalg.lstsq(
                        (C.J @ dirs) / scale[:, None], -C.F / scale, rcond=1e-13
                    )[0]
                )
            ),
            flush=True,
        )
        for it in range(args.iterations):
            C.evaluate(x)
            before = np.linalg.norm(C.F / scale)
            if max(abs(C.F[:4])) < 5e-13 and max(abs(C.F[4:])) < 1e-12:
                break
            if it and args.refresh and it % args.refresh == 0:
                _, _, vh = svd(C.J[:, pool] / scale[:, None], full_matrices=False)
                dirs[pool] = vh.T
            jac = (C.J @ dirs) / scale[:, None]
            step = dirs @ np.linalg.lstsq(jac, -C.F / scale, rcond=1e-12)[0]
            norm = np.max(abs(step))
            step *= min(1, 0.022 / max(norm, 1e-30))
            for ls in range(17):
                trial = x.copy()
                trial[: M.outer] += step / 2**ls
                if max(abs(trial[: M.outer])) > 0.25:
                    continue
                C.evaluate(trial)
                if np.linalg.norm(C.F / scale) < before:
                    x = trial
                    break
            else:
                # A fresh six-dimensional span follows a curved feasible manifold.
                C.evaluate(x)
                row = np.linalg.norm(C.J[:, pool], axis=1)
                _, _, vh = svd(C.J[:, pool] / row[:, None], full_matrices=False)
                dirs[pool] = vh.T
                scale = row
                if it % 4 == 3:
                    break
            if it % 10 == 0:
                print(
                    "step",
                    it,
                    "loads/harmonics/RMS",
                    np.max(abs(C.F[:4])),
                    np.max(abs(C.F[4:])),
                    np.mean(C.perp**2) ** 0.5,
                    flush=True,
                )
        C.evaluate(x)
        outer = x[: M.outer].reshape(p.COUNT, width)
        signed = np.fft.rfft(C.perp) / len(C.perp)
        print(
            "result",
            n,
            it,
            C.F,
            "signed RMS/max",
            np.mean(C.perp**2) ** 0.5,
            max(abs(C.perp)),
            "top harmonics",
            np.argsort(abs(signed))[-5:][::-1],
            flush=True,
        )
        # Refit the free interior profile after the true-owner geometry moves.
        wall = np.linalg.lstsq(
            p.wall_basis(C.t, 18), C.kr - p.FIRST_DIPOLE, rcond=None
        )[0]
        rec = {
            "family": "thirteen",
            "limit": 0.12,
            "degree": d,
            "outer": outer.tolist(),
            "wall": wall.tolist(),
            "mode_guard": [guard.real.tolist(), guard.imag.tolist()],
        }
        Path(args.output).write_text(json.dumps([rec], indent=2) + "\n")


if __name__ == "__main__":
    ps = argparse.ArgumentParser(description=__doc__)
    ps.add_argument(
        "--input",
        default=str(p.HERE / "counterexample_peripheral_exact_doublet_candidate.json"),
    )
    ps.add_argument("--output", required=True)
    ps.add_argument("--index", type=int, default=0)
    ps.add_argument("--weighted", action="store_true")
    ps.add_argument("--spill", type=float, default=0)
    ps.add_argument("--modes", nargs="+", type=int, default=[13])
    ps.add_argument("--control-degree", type=int, default=2)
    ps.add_argument("--refresh", type=int, default=0)
    ps.add_argument("--iterations", type=int, default=95)
    ps.add_argument("--nodes", nargs="+", type=int, default=[31, 49, 69])
    run(ps.parse_args())
