"""Exact radial minimization for CFIE backgrounds and passive monopole satellites.

Use a regular Fourier-Bessel expansion for the smooth reflected field. The free
space singular fields of active satellites are evaluated at the true locations.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, special

from counterexample_combined_layer_check import grid, matrix_block, outgoing
from counterexample_peripheral_passive_satellites import Background, SEED, flux


class MomentCheck:
    def __init__(self, bg, angles, offset, mode):
        self.bg = bg
        self.t = t = grid(angles, offset)
        self.mode = mode
        self.init = abs(bg.insert(t)) * bg.k
        self.unit = np.exp(1j * t)
        self.z = bg.sites[None, :]
        m = self.m = np.arange(-40, 41)
        self.shell = 4.83
        th = grid(194, 0.431)
        probe = self.shell / bg.k * np.exp(1j * th)
        layer = np.concatenate(
            [matrix_block(probe, b, bg.k) for b in bg.curves], axis=1
        )
        reflected = layer @ bg.density
        reflected[:, 0] += bg.incident(probe)
        self.fc = (
            np.exp(-1j * m[:, None] * th)
            @ reflected
            / len(th)
            / special.jv(abs(m), self.shell)[:, None]
        )
        self.angular = np.exp(1j * t[:, None] * m)
        # The smooth field on the native geometry only varies on the k scale.
        # Taylor expand in the small radial motion from the seed wall.
        self.basis_derivatives = [
            self.angular * special.jvp(abs(m), self.init[:, None], n=i)
            for i in range(5)
        ]
        ran = mode[1:].split("-")
        modes = (
            []
            if len(mode) == 1
            else (
                [int(ran[0])] if len(ran) == 1 else range(int(ran[0]), int(ran[1]) + 1)
            )
        )
        b = []
        for d in modes:
            if d == 0:
                b.append(np.ones(len(t)))
            else:
                b.extend((2**0.5 * np.cos(d * t), 2**0.5 * np.sin(d * t)))
        self.test = np.array(b) / len(t) if b else None
        self.guard, self.gg = bg.field(1.84 / bg.k * np.exp(1j * grid(123, 0.267)))

    def evaluate(self, beta, derivative=True):
        bg = self.bg
        active = np.flatnonzero(beta > 0)
        w = np.zeros(len(beta), complex)
        mat = np.eye(len(active)) + beta[active, None] * bg.H[np.ix_(active, active)]
        if len(active):
            w[active] = linalg.solve(mat, -beta[active] * bg.u[active])
        sw = np.r_[1, w]
        smooth = [c @ (self.fc @ sw) for c in self.basis_derivatives]
        ss = bg.k * bg.sites[active]

        def radial(x):
            uf = np.empty(len(x), complex)
            vf = uf.copy()
            vf2 = uf.copy()
            for start in range(0, len(x), 256):
                ix = slice(start, start + 256)
                e = self.unit[ix, None]
                d = (self.init[ix] + x[ix])[:, None] * e - ss
                r = abs(d)
                pr = (d * e.conj()).real / r
                h0 = outgoing(0, r)
                h1 = outgoing(1, r)
                uf[ix] = (0.25j * h0) @ w[active]
                vf[ix] = (-0.25j * h1 * pr) @ w[active]
                vf2[ix] = (-0.25j * ((h0 - h1 / r) * pr**2 + h1 * (1 - pr**2) / r)) @ w[
                    active
                ]
            u = (
                smooth[0]
                + x
                * (
                    smooth[1]
                    + x * (smooth[2] / 2 + x * (smooth[3] / 6 + x * smooth[4] / 24))
                )
                + uf
            )
            v = (
                smooth[1]
                + x * (smooth[2] + x * (smooth[3] / 2 + x * smooth[4] / 6))
                + vf
            )
            vv = smooth[2] + x * (smooth[3] + x * smooth[4] / 2) + vf2
            return u, v, vv

        x = np.zeros(len(self.t))
        for _ in range(9):
            u, v, vv = radial(x)
            step = np.real(v.conj() * u) / (abs(v) ** 2 + np.real(vv.conj() * u))
            x -= np.clip(step, -0.02, 0.02)
            if max(abs(step)) < 2e-13:
                break
        u, v, vv = radial(x)
        phase = v / abs(v)
        signed = (phase.conj() * u).imag
        target = signed if self.mode[0] == "s" else (v.conj() * u).imag
        if self.mode[0] == "f":
            target = flux(self.init + x, v, u, signed, None, None, None, None)
        out = (
            self.test @ target if self.test is not None else target / len(target) ** 0.5
        )
        guard = self.guard + self.gg @ w
        sv = linalg.svdvals(np.array([guard.real, guard.imag]))
        self.radial_shift = x
        self.signed = signed
        self.metrics = dict(
            slope_min=float(min(abs(v))),
            rms=float(np.linalg.norm(signed) / len(x) ** 0.5),
            peak=float(max(abs(u))),
            kr_shift=float(max(abs(x))),
            guard=float(np.linalg.norm(guard) / len(guard) ** 0.5),
            ratio=float(sv[-1] / sv[0]),
            moment_norm=float(np.linalg.norm(out)),
            coeff_max=float(max(abs(out))),
            fixed_rms=float(
                np.linalg.norm(radial(np.zeros(len(x)))[0]) / len(x) ** 0.5
            ),
        )
        self.radial_field = radial
        if not derivative:
            return out, None
        ubar = bg.u + bg.H @ w
        dw = -np.diag(ubar)
        if len(active):
            dw[active] += linalg.solve(mat, beta[active, None] * bg.H[active] * ubar)
        d = (self.init + x)[:, None] * self.unit[:, None] - bg.k * bg.sites
        r = abs(d)
        pr = (d * self.unit[:, None].conj()).real / r
        xi = x[:, None]
        c = [a @ self.fc[:, 1:] for a in self.basis_derivatives]
        G = (
            c[0]
            + xi * (c[1] + xi * (c[2] / 2 + xi * (c[3] / 6 + xi * c[4] / 24)))
            + 0.25j * outgoing(0, r)
        )
        du = G @ dw
        if self.mode[0] == "s":
            Jac = (phase.conj()[:, None] * du).imag
        else:
            dg = (
                c[1]
                + xi * (c[2] + xi * (c[3] / 2 + xi * c[4] / 6))
                - 0.25j * outgoing(1, r) * pr
            ) @ dw
            ds = (
                -(v.conj()[:, None] * du + u[:, None] * dg.conj()).real
                / (abs(v) ** 2 + (u.conj() * vv).real)[:, None]
            )
            Jac = (v.conj()[:, None] * du + u[:, None] * dg.conj()).imag + (
                vv.conj() * u
            ).imag[:, None] * ds
        if self.mode[0] == "f":
            _, Jac = flux(
                self.init + x, v, u, signed, ds, dg + vv[:, None] * ds, du, Jac
            )
        return out, (self.test @ Jac if self.test is not None else Jac / len(x) ** 0.5)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("--record")
    parser.add_argument("--mode", default="s1-13")
    parser.add_argument("--nodes", type=int, default=96)
    parser.add_argument("--angles", type=int, default=2048)
    parser.add_argument("--steps", type=int, default=0)
    parser.add_argument("--output")
    parser.add_argument("--fit-wall", nargs="*", type=int, default=[])
    parser.add_argument("--graf-check", action="store_true")
    args = parser.parse_args()
    data = json.loads(Path(args.input).read_text())
    owner = (
        Path(args.record)
        if args.record
        else SEED.with_name(data.get("owner", SEED.name))
    )
    record = json.loads(owner.read_text())[0]
    row = next(r for r in data["results"] if r["mode"] == args.mode)
    beta = np.array(row["beta"])
    sites = np.array(data["positions"]) @ np.array([1, 1j])
    sel = beta > 1e-14
    beta = beta[sel]
    sites = sites[sel]
    bg = Background(record, sites, args.nodes, 0.4591)
    test = MomentCheck(bg, args.angles, 0.847, args.mode)
    for it in range(args.steps + 1):
        r, J = test.evaluate(beta, derivative=it < args.steps)
        print(
            it,
            test.metrics,
            "active",
            len(beta),
            "beta range",
            min(beta),
            max(beta),
            flush=True,
        )
        if np.linalg.norm(r) < 2e-14 or it == args.steps:
            break
        d = np.linalg.lstsq(J, -r, rcond=1e-12)[0]
        step = min(1, min(-0.9 * beta[d < 0] / d[d < 0], default=1))
        old = np.linalg.norm(r)
        for _ in range(14):
            candidate = beta + step * d
            rr, _ = test.evaluate(candidate, False)
            if (
                np.linalg.norm(rr) < old
                and test.metrics["guard"] >= 3
                and test.metrics["ratio"] >= 0.35
            ):
                beta = candidate
                break
            step *= 0.5
        else:
            break
    test.evaluate(beta, False)

    def inspect(coeff):
        deg = (len(coeff) - 1) // 2
        phase = test.t[:, None] * np.arange(1, deg + 1)
        c = np.array(coeff)
        shift = c[0] + np.cos(phase) @ c[1 : 1 + deg] + np.sin(phase) @ c[deg + 1 :]
        u = test.radial_field(shift)[0]
        print(
            "explicit radial Fourier wall, order, native RMS, peak",
            deg,
            np.linalg.norm(u) / len(u) ** 0.5,
            max(abs(u)),
            flush=True,
        )

    if args.graf_check:
        from types import SimpleNamespace
        from counterexample_peripheral_band_audit import central_coefficients

        w = linalg.solve(np.eye(len(beta)) + beta[:, None] * bg.H, -beta * bg.u)
        dens = bg.density @ np.r_[1, w]
        cuts = np.cumsum([len(b.points) for b in bg.curves[:-1]])
        source = SimpleNamespace(
            k=bg.k, alpha=bg.alpha, boundaries=bg.curves, densities=np.split(dens, cuts)
        )
        orders, cc = central_coefficients(source, 54)
        rr = test.init + test.radial_shift
        z = rr / bg.k * test.unit
        reval = (
            special.jv(orders, rr[:, None]) * np.exp(1j * test.t[:, None] * orders)
        ) @ cc + 0.25j * outgoing(0, bg.k * abs(z[:, None] - bg.sites)) @ w
        orig = test.radial_field(test.radial_shift)[0]
        print(
            "independent Graf evaluation, actual residual and discrepancy RMS",
            np.linalg.norm(reval) / len(z) ** 0.5,
            np.linalg.norm(reval - orig) / len(z) ** 0.5,
            flush=True,
        )
    coeff = data.get("wall_correction")
    if coeff is not None:
        inspect(coeff)
    for deg in args.fit_wall:
        if 2 * deg >= len(test.t):
            raise ValueError("angular grid undersamples Fourier wall")
        a = (
            np.fft.rfft(test.radial_shift)[: deg + 1]
            / len(test.t)
            * np.exp(-1j * np.arange(deg + 1) * test.t[0])
        )
        coeff = np.r_[a[0].real, 2 * a[1:].real, -2 * a[1:].imag].tolist()
        inspect(coeff)
    if args.output:
        rec = dict(
            owner=owner.name,
            positions=np.column_stack((sites.real, sites.imag)).tolist(),
            results=[dict(mode=args.mode, beta=beta.tolist())],
        )
        if coeff is not None:
            rec["wall_correction"] = coeff
        Path(args.output).write_text(json.dumps(rec, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
