"""Minimize the measured far-field change on insertion of the tuned asymmetric oval."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, optimize

from counterexample_combined_layer_check import Boundary, grid, matrix_block
from counterexample_exponential_curvature_insert import (
    curvature_coefficients,
    profile_from_spectrum,
    tune,
)
from counterexample_product_gap_control import Fit, coord, inner_cut
from counterexample_protected_sector_shape_control import single_block, tangential


def rms(u):
    return np.sqrt(np.mean(abs(u) ** 2))


def far_matrix(curves, k, t):
    directions = np.exp(-1j * t[:, None])
    return np.column_stack(
        [
            0.25
            * k
            * np.exp(-1j * k * (directions * c.points).real)
            * (1 + (directions * c.normal).real)
            * c.weight
            for c in curves
        ]
    )


def conormal(curves, k, A, S, direction, mu, inc):
    normal = np.concatenate([c.normal for c in curves])
    weight = np.concatenate([c.weight for c in curves])
    adjoint = (A.T @ (weight * mu) + 1j * k * (S.T @ (weight * mu))) / weight - mu
    hypersingular = tangential(S @ tangential(mu, curves), curves) + k * k * (
        normal.real * (S @ (normal.real * mu)) + normal.imag * (S @ (normal.imag * mu))
    )
    return 1j * k * (normal * direction).real * inc + hypersingular - 1j * k * adjoint


class FarFit:
    def __init__(
        self, record, n, nwall, nout, offset, pars, balanced=True, adapt=False
    ):
        self.model = Fit(
            n, record["degree"], offset, record["k"], balanced, angles=nwall
        )
        if adapt:
            # Fix one smooth change of variable for the complete optimization run.
            # The nose can turn sharply over a short radial distance.
            count = 16384
            ref = Fit(count, record["degree"], 0, record["k"], False, angles=12)
            z, _ = ref.geometry(np.asarray(record["x"][:-1]))
            m = np.fft.fftfreq(count, 1 / count)
            local = []
            for idx, points in enumerate(np.split(z, 2)):
                spec = np.fft.fft(points)
                dz = np.fft.ifft(1j * m * spec)
                dz2 = np.fft.ifft(-m * m * spec)
                logd = dz2 / dz
                r = abs(points)
                rate = (
                    abs(dz) * (1 + 1.8 * np.exp(-(((r - 2.4) / 1.6) ** 4)))
                    + 1.2 * np.sqrt(0.04 + logd.imag**2)
                    + 0.35 * np.sqrt(0.04 + logd.real**2)
                )
                arc = np.r_[0, np.cumsum((rate + np.roll(rate, -1)) / 2)]
                t = np.interp(
                    (np.arange(n) + offset) * arc[-1] / n,
                    arc,
                    np.r_[grid(count), 2 * np.pi],
                )
                local.append(coord(t, idx))
            M = self.model
            M.r, M.theta, M.y = [
                np.concatenate([c[j] for c in local]) for j in range(3)
            ]
            M.cut = inner_cut(M.r)
            t = np.clip((M.r - 2.085) / (3.61 - 2.085), 0, 1)
            M.bump = (4 * t * (1 - t)) ** 4
        self.k = record["k"]
        self.nobs = nout
        self.obs = grid(nout, offset + 0.21)
        self.guard = 1.84 / self.k * np.exp(1j * grid(nwall + 3, offset + 0.31))
        scale = pars[0] / self.k
        rho = curvature_coefficients(0.01, *pars[1:])
        self.wall = Boundary(
            scale
            * profile_from_spectrum(grid(nwall, offset + 0.17), rho)
            * np.exp(1j * record["insert_orientation"])
        )
        self.D = matrix_block(self.wall.points, self.wall, self.k, True)
        self.outputI = far_matrix([self.wall], self.k, self.obs)
        self.previous = None

    def evaluate(self, x, jac=False):
        if self.previous is None or not np.array_equal(self.previous, x):
            z, vel = self.model.geometry(x[:-1])
            self.previous = x.copy()
            c = [Boundary(p) for p in np.split(z, 2)]
            allc = c + [self.wall]
            k = self.k
            nu = np.exp(-1j * x[-1])
            wi = self.wall.points
            A = np.block([[matrix_block(t.points, s, k, t is s) for s in c] for t in c])
            lu = linalg.lu_factor(A)
            B = np.vstack([matrix_block(t.points, self.wall, k) for t in c])
            C = np.column_stack([matrix_block(wi, s, k) for s in c])
            inc = np.exp(1j * k * (z * nu).real)
            iw = np.exp(1j * k * (wi * nu).real)
            ig = np.exp(1j * k * (self.guard * nu).real)
            native_mu, elimination = np.hsplit(
                linalg.lu_solve(lu, np.column_stack([-inc, B])), [1]
            )
            native_mu = native_mu[:, 0]
            trace = iw + C @ native_mu
            schur = linalg.lu_factor(self.D - C @ elimination)
            mi = linalg.lu_solve(schur, -trace)
            correction = -elimination @ mi
            outputN = far_matrix(c, k, self.obs)
            reduced = self.outputI - outputN @ elimination
            change = reduced @ mi
            far = outputN @ native_mu
            G = np.column_stack([matrix_block(self.guard, s, k) for s in c])
            guard = ig + G @ native_mu
            scale = rms(far)
            ga = rms(guard)
            q = np.mean(guard * guard)
            rank = np.sqrt((ga * ga - abs(q)) / (ga * ga + abs(q)))
            norm = change / scale
            self.transfer_data = schur, reduced, trace
            self.metrics = dict(
                far_relative=float(rms(norm)),
                far_rms=float(rms(change)),
                guard=float(ga),
                rank=float(rank),
                trace=float(rms(trace)),
                native_far=float(scale),
                peak=float(max(abs(norm))),
            )
            self.res = np.r_[
                norm.real / np.sqrt(len(norm)),
                norm.imag / np.sqrt(len(norm)),
                0.4 * min(0, ga - 1),
                0.4 * min(0, rank - 0.28),
            ]
            self.J = None
            self.context = (
                nu,
                c,
                allc,
                A,
                B,
                C,
                lu,
                schur,
                elimination,
                native_mu,
                mi,
                correction,
                inc,
                iw,
                ig,
                z,
                vel,
                outputN,
                reduced,
                G,
                guard,
                scale,
                far,
                norm,
                ga,
                rank,
                q,
            )
        if not jac:
            return self.res
        if self.J is not None:
            return self.J
        (
            nu,
            c,
            allc,
            A,
            B,
            C,
            lu,
            schur,
            elimination,
            mu,
            mi,
            correction,
            inc,
            iw,
            ig,
            z,
            vel,
            outputN,
            reduced,
            G,
            guard,
            scale,
            far,
            norm,
            ga,
            rank,
            q,
        ) = self.context
        k = self.k
        S = np.block([[single_block(t, s, k, t is s) for s in allc] for t in allc])
        nf = len(z)
        cn = conormal(c, k, A, S[:nf, :nf], nu, mu, inc)
        aug = conormal(
            allc,
            k,
            np.block([[A, B], [C, self.D]]),
            S,
            nu,
            np.r_[mu + correction, mi],
            np.r_[inc, iw],
        )[:nf]
        V = (np.conj(np.concatenate([b.normal for b in c]))[:, None] * vel).real
        rhs = np.column_stack([-cn[:, None] * V, -1j * k * (z * nu).imag * inc])
        dm = linalg.lu_solve(lu, rhs)
        dg = G @ dm
        dg[:, -1] += 1j * k * (self.guard * nu).imag * ig
        dFar = outputN @ dm
        rhsO = np.column_stack([-(aug - cn)[:, None] * V, np.zeros(nf)])
        h = linalg.lu_solve(lu, rhsO)
        trace_der = C @ (dm + h)
        trace_der[:, -1] += 1j * k * (self.wall.points * nu).imag * iw
        dmi = linalg.lu_solve(schur, -trace_der)
        dChange = outputN @ h + reduced @ dmi
        dScale = (far.conj()[:, None] * dFar).real.mean(axis=0) / scale
        dNorm = (dChange - norm[:, None] * dScale) / scale
        de = 2 * (guard.conj()[:, None] * dg).real.mean(axis=0)
        dp = 2 * (q.conjugate() / abs(q) * (guard[:, None] * dg).mean(axis=0)).real
        da = de / (2 * ga)
        dr = ((de - dp) - rank**2 * (de + dp)) / (2 * rank * (ga * ga + abs(q)))
        self.J = np.vstack(
            [
                dNorm.real / np.sqrt(len(norm)),
                dNorm.imag / np.sqrt(len(norm)),
                0.4 * (ga < 1) * da,
                0.4 * (rank < 0.28) * dr,
            ]
        )
        return self.J


def main(a):
    record = json.loads(a.record.read_text())
    if a.end_certificate:
        from counterexample_exponential_end_access import (
            C,
            SCALE,
            expi,
            in_material,
            native_record,
            num,
            outside,
            path,
            q_coeffs,
        )

        host = native_record(a.record.resolve())
        transform = SCALE * expi(num([".7319", ".7322"]))
        for j in range(4):
            accessible = True
            for z, w, end in path(j, q_coeffs()):
                Z = transform * z
                W = transform * C(w.real, -w.imag)
                accessible = accessible and outside(Z, host) and outside(W, host)
                if end:
                    if j in (0, 3):
                        assert accessible, j
                        print("accessible entire ray and tail", j, flush=True)
                    else:
                        assert in_material(Z, host), j
                        print("endpoint in native material", j, flush=True)
        return
    pars = record.get("insert_parameters")
    if pars is None:
        pars = tune(0.01, 32)[0].tolist()
    x = np.asarray(record["x"])
    model = FarFit(record, a.nodes[0], a.wall, a.angles, 0.237, pars, adapt=a.adapt)
    if a.verify:
        for j, n in enumerate(a.nodes):
            model = FarFit(
                record,
                n,
                a.wall + 12 * j,
                a.angles + 10 * j,
                0.363 + 0.131 * j,
                pars,
                not a.raw,
                a.adapt,
            )
            model.evaluate(x)
            print("holdout", n, model.metrics, flush=True)
            if a.spectrum:
                schur, reduced, trace = model.transfer_data
                T = -linalg.lu_solve(schur, reduced.T, trans=1).T
                _, s, vh = linalg.svd(T, full_matrices=False)
                projection = vh @ trace
                print(
                    "trace-to-far singular values, RMS scaling",
                    s[:9] * np.sqrt(len(trace) / len(model.obs)),
                    "far energy fractions",
                    abs(s[:7] * projection[:7]) ** 2 / linalg.norm(s * projection) ** 2,
                    flush=True,
                )
            if a.independent:
                from counterexample_asymmetric_resonant_insert import compare

                rho = curvature_coefficients(0.01, *pars[1:])

                def profile(theta, *unused):
                    return profile_from_spectrum(theta, rho)

                print(
                    "independent full solve",
                    compare(
                        record, pars[:3], 0.01, n, record["insert_orientation"], profile
                    ),
                    flush=True,
                )
        return
    model.evaluate(x)
    print("start", model.metrics, flush=True)
    if a.check:
        rng = np.random.default_rng(5)
        d = rng.normal(size=len(x))
        d /= linalg.norm(d)
        h = 4e-6
        ana = model.evaluate(x, True) @ d
        fd = (model.evaluate(x + h * d) - model.evaluate(x - h * d)) / (2 * h)
        print(
            "far derivative mismatch",
            linalg.norm((fd - ana)[:-2]) / linalg.norm(fd[:-2]),
            "guards",
            ana[-2:],
            fd[-2:],
            flush=True,
        )
    best = np.inf
    count = 0

    def loss(q):
        nonlocal best, count
        count += 1
        res = model.evaluate(q)
        val = linalg.norm(res)
        if val < best:
            best = val
            rec = dict(record)
            rec.update(
                x=q.tolist(),
                insert_parameters=pars,
                training_nodes=a.nodes[0],
                training=model.metrics,
            )
            a.output.write_text(json.dumps(rec, indent=2) + "\n")
            print("accepted", count, model.metrics, flush=True)
        return res

    ub = np.r_[np.full(model.model.width, 0.6), 0.4, 0.085, 0.32, 2 * np.pi]
    lb = -ub
    lb[-2] = -0.12
    scales = np.r_[np.full(model.model.width, 0.035), 0.04, 0.02, 0.035, 0.05]
    # The trust box avoids ineffective steps in nearly invisible Fourier modes.
    radius = np.r_[np.full(model.model.width, 0.10), 0.16, 0.04, 0.12, 0.25]
    selected = (
        np.arange(len(x)) if not a.few else np.array([0, 1, 2, 7, 8, 13, 14, 15, 16])
    )
    eye = np.eye(len(x))[selected]
    last = None
    approximation = None
    updates = 0

    def extend(q):
        v = x.copy()
        v[selected] = q
        return v

    def jacobian(q):
        nonlocal last, approximation, updates
        v = extend(q)
        if not a.finite:
            return model.evaluate(v, True)[:, selected]
        base = model.evaluate(v).copy()
        if last is None or updates % 4 == 0:
            delta = 2e-5
            approximation = np.column_stack(
                [(model.evaluate(v + delta * d) - base) / delta for d in eye]
            )
            model.evaluate(v)
        else:
            step = q - last[0]
            if step @ step > 1e-20:
                approximation += np.outer(
                    base - last[1] - approximation @ step, step
                ) / (step @ step)
        updates += 1
        last = (q.copy(), base)
        return approximation.copy()

    result = optimize.least_squares(
        lambda q: loss(extend(q)),
        x[selected],
        jac=jacobian,
        bounds=(
            np.maximum(lb, x - radius)[selected],
            np.minimum(ub, x + radius)[selected],
        ),
        x_scale=scales[selected],
        max_nfev=a.steps,
        ftol=2e-8,
        gtol=1e-12,
    )
    print(result.message, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--record",
        type=Path,
        default=Path(__file__).with_name(
            "counterexample_asymmetric_native_choice.json"
        ),
    )
    p.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("counterexample_direct_far_candidate.json"),
    )
    p.add_argument("--nodes", type=int, nargs="+", default=[580])
    p.add_argument("--angles", type=int, default=231)
    p.add_argument("--wall", type=int, default=96)
    p.add_argument("--steps", type=int, default=30)
    p.add_argument("--check", action="store_true")
    p.add_argument("--verify", action="store_true")
    p.add_argument("--raw", action="store_true")
    derivatives = p.add_mutually_exclusive_group()
    derivatives.add_argument(
        "--finite", dest="finite", action="store_true", default=True
    )
    derivatives.add_argument(
        "--analytic",
        dest="finite",
        action="store_false",
        help="reproduce the coarse warm start using shape derivatives",
    )
    p.add_argument("--few", action="store_true")
    p.add_argument("--adapt", action="store_true")
    p.add_argument("--spectrum", action="store_true")
    p.add_argument("--independent", action="store_true")
    p.add_argument(
        "--end-certificate",
        action="store_true",
        help="check the four interval-bounded decay ends against this original host",
    )
    main(p.parse_args())
