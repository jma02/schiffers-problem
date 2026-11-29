"""Bordered continuation of a physical one-wave, thirteen-owner Dirichlet field.

Two temporary boundary loads fix the resonant dipole during shape steps. The
loads are removed before physical single-plane-wave verification.
"""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.optimize import least_squares
import counterexample_peripheral_shapes as phys
from counterexample_peripheral_shapes import Model, kernels, incident


class Bordered(Model):
    def __init__(self, *args, adapt_sources=False, oversample=1, **kwargs):
        super().__init__(*args, **kwargs)
        self.adapt_sources = adapt_sources
        self.test_n = self.owner_n * oversample
        self.source_ratio = kwargs.get("source_ratio", 0.60)
        self.source_t = phys.grid(self.owner_n, 0.69)
        self.source_B = phys.polar_basis(self.source_t, self.degree)
        if oversample > 1:
            tt = phys.grid(self.test_n, kwargs.get("owner_offset", 0.21))
            self.B = phys.polar_basis(tt, self.degree)
            self.owner_rad = np.exp(1j * tt)
        self.test_modes = (
            np.rint(np.fft.fftfreq(self.owner_n) * self.owner_n).astype(int)
            % self.test_n
        )
        c = phys.CENTERS
        self.channel = np.repeat(np.column_stack((c, c.conj())), self.test_n, axis=0)
        self.P = self.projection @ self.guard_kernel
        self.guard_inc = self.projection @ incident(self.guard_z)

    def test(self, A):
        if self.test_n == self.owner_n:
            return A
        shaped = A.reshape((phys.COUNT, self.test_n) + A.shape[1:])
        F = np.fft.fft(shaped, axis=1) / self.test_n
        return F[:, self.test_modes].reshape((self.owner_n * phys.COUNT,) + A.shape[1:])

    def evaluate(self, x):
        if self.last is not None and np.array_equal(x, self.last):
            return
        self.last = x.copy()
        m = x[: self.outer].reshape(phys.COUNT, self.width)
        if self.adapt_sources:
            sr, _ = self.points(m, self.source_B, np.exp(1j * self.source_t))
            cc = np.repeat(phys.CENTERS, self.owner_n)
            self.sources = cc + self.source_ratio * (sr - cc)
            self.guard_kernel = kernels(self.guard_z, self.sources)
            self.P = self.projection @ self.guard_kernel
        owner, dr = self.points(m, self.B, self.owner_rad)
        od = np.tile(self.owner_rad, phys.COUNT)
        A, dA = kernels(owner, self.sources, od)
        wave = incident(owner)
        if self.reference_guard is None:
            self.reference_guard = (
                self.P @ lu_solve(lu_factor(self.test(A)), -self.test(wave))
                + self.guard_inc
            )
        H = np.block(
            [
                [self.test(A), self.test(self.channel)],
                [self.P, np.zeros((2, 2), complex)],
            ]
        )
        lu = lu_factor(H)
        f = lu_solve(lu, np.r_[-self.test(wave), self.reference_guard - self.guard_inc])
        weights, loads = f[:-2], f[-2:]
        grad = (
            1j * phys.K * np.real(od * np.exp(-1j * phys.ALPHA)) * wave + dA @ weights
        )
        self.wallpoint_error = max(abs(wave + A @ weights + self.channel @ loads))
        rhs = np.zeros((len(wave), self.outer), complex)
        for j in range(phys.COUNT):
            rows = slice(j * self.test_n, (j + 1) * self.test_n)
            cols = slice(j * self.width, (j + 1) * self.width)
            rhs[rows, cols] = -(grad[rows] * dr[j])[:, None] * self.B
        df = lu_solve(lu, np.vstack((self.test(rhs), np.zeros((2, self.outer)))))
        dw, dloads = df[:-2], df[-2:]
        radius = (phys.FIRST_DIPOLE + self.wall_basis @ x[self.outer :]) / phys.K
        z = radius * self.rad
        A, dA = kernels(z, self.sources, self.rad)
        wave = incident(z)
        u = wave + A @ weights
        ugrad = (
            1j * phys.K * np.real(self.rad * np.exp(-1j * phys.ALPHA)) * wave
            + dA @ weights
        )
        jac = np.column_stack((A @ dw, (ugrad / phys.K)[:, None] * self.wall_basis))
        LJ = np.zeros((2, len(x)), complex)
        LJ[:, : self.outer] = dloads
        self.radial_phase = ugrad / abs(ugrad)
        self.field_jac = np.vstack((jac.real, jac.imag))
        self.load_jac = np.vstack((LJ.real, LJ.imag))
        self.loads = loads
        self.residual = np.r_[u.real, u.imag] / np.sqrt(len(u))
        self.jac = self.field_jac / np.sqrt(len(u))
        self.weight_derivatives = dw
        self.weights = weights
        self.field = u
        self.guard = incident(self.guard_z) + self.guard_kernel @ weights
        self.radius = radius

    def unload(self, x):
        x = x.copy()
        for _ in range(18):
            self.evaluate(x)
            load = np.r_[self.loads.real, self.loads.imag]
            if max(abs(load)) < 2e-13:
                break
            jac = self.load_jac[:, : self.outer]
            step = np.linalg.lstsq(jac, -load, rcond=1e-11)[0]
            old = np.linalg.norm(load)
            for j in range(14):
                trial = x.copy()
                trial[: self.outer] += step / 2**j
                self.evaluate(trial)
                if np.linalg.norm(self.loads) < old:
                    x = trial
                    break
            else:
                break
        self.evaluate(x)
        return x


def optimize(args):
    phys.configure("thirteen")
    phys.LIMIT = 0.12
    records = []
    seed = None
    if args.input:
        seed = json.loads(Path(args.input).read_text())[-1]
    for degree in args.degrees:
        model = Bordered(degree, args.nodes, args.angles, wall_degree=18)
        x0 = phys.zero_init(degree, 18)
        model.evaluate(x0)
        x = phys.zero_init(degree, 18, seed)
        if seed is not None and "guard" in seed:
            model.reference_guard = np.array(seed["guard"][0]) + 1j * np.array(
                seed["guard"][1]
            )
            model.last = None
        elif seed is not None:
            natural = Model(degree, args.nodes, args.angles)
            natural.evaluate(x)
            model.reference_guard = model.projection @ natural.guard
            model.last = None
        x = model.unload(x)
        start = model.metrics()
        caps = np.r_[
            np.tile(
                np.r_[0.12, np.repeat(0.13 / np.sqrt(np.arange(1, degree + 1)), 2)],
                phys.COUNT,
            ),
            np.full(37, 0.4),
        ]
        for weight in [args.weight]:
            fixed_phase = model.radial_phase.copy()
            harmonics = np.array([np.cos(13 * model.t), np.sin(13 * model.t)])
            signed_projection = np.column_stack(
                (-harmonics * fixed_phase.imag, harmonics * fixed_phase.real)
            ) / np.sqrt(len(model.t))

            def f(t):
                model.evaluate(t)
                return np.r_[
                    model.residual,
                    weight * model.loads.real,
                    weight * model.loads.imag,
                    args.mode_weight * (signed_projection @ model.residual),
                ]

            def j(t):
                model.evaluate(t)
                return np.vstack(
                    (
                        model.jac,
                        weight * model.load_jac,
                        args.mode_weight * (signed_projection @ model.jac),
                    )
                )

            fit = least_squares(
                f,
                np.clip(x, -caps + 1e-12, caps - 1e-12),
                jac=j,
                bounds=(-caps, caps),
                max_nfev=args.iterations,
                ftol=1.0e-10,
                xtol=1.0e-10,
                gtol=1.0e-12,
                x_scale="jac",
            )
            model.evaluate(fit.x)
            native_before = model.metrics()
            orig_load = max(abs(model.loads))
            x = model.unload(fit.x)
        print(
            "degree nfev initial/bordered/restored RMS max guard ratio, load before/after",
            degree,
            fit.nfev,
            start,
            native_before,
            model.metrics(),
            orig_load,
            max(abs(model.loads)),
            flush=True,
        )
        rec = {
            "family": "thirteen",
            "limit": phys.LIMIT,
            "degree": degree,
            "outer": x[: model.outer].reshape(phys.COUNT, -1).tolist(),
            "wall": x[model.outer :].tolist(),
            "guard": [
                model.reference_guard.real.tolist(),
                model.reference_guard.imag.tolist(),
            ],
        }
        records.append(rec)
        seed = rec
        if args.output:
            Path(args.output).write_text(json.dumps(records, indent=2) + "\n")
        for n, ratio in (
            (args.nodes, 0.60),
            (args.nodes + 16, 0.65),
            (args.nodes + 32, 0.69),
        ):
            natural = Model(
                degree,
                n,
                380,
                source_ratio=ratio,
                owner_offset=0.471,
                observation_offset=0.833,
            )
            print("physical", degree, n, ratio, *natural.verify(x, 121), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--degrees", nargs="+", type=int, default=[1, 2, 3])
    p.add_argument("--nodes", type=int, default=27)
    p.add_argument("--angles", type=int, default=72)
    p.add_argument("--weight", type=float, default=10)
    p.add_argument("--mode-weight", type=float, default=0)
    p.add_argument("--iterations", type=int, default=80)
    p.add_argument("--input")
    p.add_argument("--output")
    optimize(p.parse_args())
