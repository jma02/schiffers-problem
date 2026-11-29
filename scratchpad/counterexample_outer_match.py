"""Fit only the two outer passage mouths to the target chamber eigenspace."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, optimize

from counterexample_combined_layer_check import Boundary, grid, matrix_block
from counterexample_expanding_sectors import Trial, matrix, plane
from counterexample_two_inward_faces import ANGLE, BASE, bodies, smooth
from counterexample_two_inward_incidence import trial_space

DEFAULT = Path(__file__).with_name("counterexample_two_inward_faces_fitted.json")
MOUTHS = np.deg2rad([4.5, 85.5])
WIDTH = 0.20
BOUNDS = np.array([0.18, 0.18, 0.50, 0.50, 0.40, 0.40])
K = json.loads(BASE.read_text())["k"]


def deform(z, p):
    # Composition of two dilations about the mouth centers, an angular turn,
    # then a radial translation. All four maps fix r <= 18.6 pointwise.
    out = z.copy()
    changed = abs(z) > 18.6
    r = abs(z[changed])
    theta = np.angle(z[changed])
    cutoff = smooth((r - 18.6) / 2.4)
    for c, v in zip(MOUTHS, p[2:4]):
        d = theta - c
        theta = theta + cutoff * v * np.sin(d) * np.exp(-(1 - np.cos(d)) / WIDTH**2)
    theta = theta + cutoff * (p[0] * np.cos(theta) + p[1] * np.sin(theta))
    dr = 0
    for c, h in zip(MOUTHS, p[4:6]):
        dr += h * np.exp(-(1 - np.cos(theta - c)) / WIDTH**2)
    out[changed] = (r + cutoff * dr) * np.exp(1j * theta)
    return out


def native(record, n, offset):
    return [
        Boundary(deform(c.points, record["outer"]))
        for c in bodies(n, record["parameters"], 0.01, offset)
    ]


def summarize(w, q):
    amplitude = np.sqrt(np.mean(abs(w) ** 2, axis=0))
    phase = abs(np.mean(w * w, axis=0))
    rank = np.sqrt(np.maximum(0, (amplitude**2 - phase) / (amplitude**2 + phase)))
    residual = w - q @ (q.T @ w)
    error = np.sqrt(np.mean(abs(residual) ** 2, axis=0)) / amplitude
    return error, amplitude, rank


class Forward:
    def __init__(self, n, params, offset, ng=97):
        self.ref = bodies(n, params, 0.01, offset)
        self.guard = 1.84 / K * np.exp(1j * grid(ng, offset + 0.29))
        self.Q = trial_space(self)
        self.shape = None

    def fields(self, p, angles):
        if self.shape is None or not np.array_equal(self.shape, p):
            self.shape = p.copy()
            curves = [Boundary(deform(c.points, p)) for c in self.ref]
            self.z = np.concatenate([c.points for c in curves])
            self.lu = linalg.lu_factor(matrix(curves, K), check_finite=False)
            self.G = np.column_stack([matrix_block(self.guard, c, K) for c in curves])
        return plane(K, self.guard, angles) - self.G @ linalg.lu_solve(
            self.lu, plane(K, self.z, angles), check_finite=False
        )

    def metric(self, p, a):
        w = self.fields(p, np.atleast_1d(a))
        e, g, r = summarize(w, self.Q)
        return dict(match=float(e[0]), guard=float(g[0]), rank=float(r[0]))

    def diagnostics(self, p):
        angles = grid(256, 0.0)
        w = self.fields(p, angles)
        u, s, _ = linalg.svd(w, full_matrices=False)
        u2 = u[:, :2]
        principal = linalg.svdvals(u2 - self.Q @ (self.Q.T @ u2))
        freq = np.fft.fftfreq(len(angles), 1 / len(angles)).astype(int)
        dense = 8192
        t = grid(dense)
        co = np.zeros((len(w), dense), complex)
        coeff = np.fft.fft(w, axis=1) / len(angles)
        co[:, freq % dense] = coeff
        wave = dense * np.fft.ifft(co, axis=1)
        err, g, rank = summarize(wave, self.Q)
        accepted = (g > 0.50) & (rank > 0.1201)
        idx = np.argmin(np.where(accepted, err, np.inf))

        def point(t):
            return summarize(coeff @ np.exp(1j * freq * t), self.Q)

        candidates = [t[idx]]
        for quantity, floor, col in [(g, 0.50, 1), (rank, 0.120001, 2)]:
            for i in np.flatnonzero(
                (quantity - floor) * (np.roll(quantity, -1) - floor) < 0
            ):
                z = optimize.brentq(
                    lambda v: point(v)[col] - floor, t[i], t[i] + 2 * np.pi / dense
                )
                v = point(z)
                if v[1] > 0.49999999 and v[2] > 0.12:
                    candidates.append(z)
        for i in np.flatnonzero(
            (err <= np.roll(err, 1)) & (err < np.roll(err, -1)) & accepted
        ):
            da = 2 * np.pi / dense
            z = optimize.minimize_scalar(
                lambda v: point(v)[0], bounds=(t[i] - da, t[i] + da), method="bounded"
            ).x
            v = point(z)
            if v[1] > 0.5 and v[2] > 0.12:
                candidates.append(z)
        chosen = min(candidates, key=lambda t: point(t)[0])
        print("continuous incidence best", chosen, point(chosen), flush=True)
        tr = wave - u2 @ (u2.conj().T @ wave)
        tail = np.sqrt(np.mean(abs(tr) ** 2, axis=0))
        print(
            "incidence scan",
            dict(
                angle=t[idx],
                match=err[idx],
                guard=g[idx],
                rank=rank[idx],
                relative_response_sv=(s[:5] / s[0]).tolist(),
                principal_residuals=principal.tolist(),
                strong_max_tail=np.max((tail / g)[accepted]),
            ),
            flush=True,
        )
        self.u2 = u2
        return chosen


def channel_fit(F, x, rec, a):
    x[-1] = F.diagnostics(x[:6])
    U = F.u2
    R = U - F.Q @ (F.Q.T @ U)
    H = R.conj().T @ R
    B = U.T @ U
    current = U.conj().T @ F.fields(x[:6], x[[-1]])[:, 0]
    current /= linalg.norm(current)

    def c(y):
        return np.array([np.cos(y[0]), np.sin(y[0]) * np.exp(1j * y[1])])

    def cost(y):
        v = c(y)
        return 1000 * (v.conj() @ H @ v).real

    rank = 0.1235
    ceil = (1 - rank**2) / (1 + rank**2)
    trials = []
    for phase in np.linspace(-np.pi, np.pi, 7)[:-1]:
        res = optimize.minimize(
            cost,
            [0.8, phase],
            constraints=[dict(type="ineq", fun=lambda y: ceil - abs(c(y) @ B @ c(y)))],
            method="SLSQP",
            options={"ftol": 1e-13, "maxiter": 80},
        )
        if res.success:
            trials.append((res.fun, c(res.x)))
    low = min(v for v, _ in trials)
    target = max(
        (q for v, q in trials if v < low + 1e-7), key=lambda v: abs(v.conj() @ current)
    )
    orth = np.array([-target[1].conjugate(), target[0].conjugate()])
    print(
        "best two-mode target at guard rank",
        rank,
        "relative error",
        np.sqrt(low / 1000),
        flush=True,
    )

    def residual(v):
        amp = U.conj().T @ F.fields(v[:6], v[[-1]])[:, 0]
        z = (orth.conj() @ amp) / (target.conj() @ amp)
        return np.array([z.real, z.imag])

    scales = np.array([0.04, 0.04, 0.10, 0.10, 0.18, 0.18, 0.035])
    delta = 2e-5
    for it in range(a.steps):
        z = residual(x)
        met = F.metric(x[:6], x[-1])
        print("channel fit", it, linalg.norm(z), met, "controls", x, flush=True)
        saved = dict(
            parameters=rec["parameters"],
            cutoff=18.6,
            k=K,
            outer=x[:6].tolist(),
            outer_incidence=x[-1],
            outer_training_nodes=a.nodes[0],
            outer_training=met,
        )
        a.output.write_text(json.dumps(saved, indent=2) + "\n")
        if linalg.norm(z) < 5e-6:
            break
        J = (
            np.column_stack([(residual(x + delta * d) - z) / delta for d in np.eye(7)])
            * scales
        )
        step = linalg.lstsq(J, -z)[0]
        step = step * min(1.0, 0.75 / max(abs(step))) * scales
        for factor in (1.0, 0.5, 0.25, 0.125, 0.0625):
            q = x + factor * step
            if (
                (abs(q[:6]) < BOUNDS).all()
                and linalg.norm(residual(q)) < linalg.norm(z)
                and F.metric(q[:6], q[-1])["guard"] > 0.52
            ):
                x = q
                break
        else:
            break


def main(a):
    rec = json.loads(a.record.read_text())
    p = np.array(rec.get("outer", np.zeros(6)))
    alpha = rec.get("outer_incidence", 3.764389)
    x = np.r_[p, alpha]
    if a.range_check:
        F = Forward(a.nodes[0], rec["parameters"], 0.417, ng=131)
        directions = grid(236, 0.19)
        patterns = np.array(
            [
                [0, 0, 0, 0, 0, 0],
                [0.10, -0.10, 0, 0, 0, 0],
                [0, 0, 0.35, -0.35, 0, 0],
                [0, 0, 0, 0, 0.30, -0.30],
            ]
        )
        for i, params in enumerate(patterns):
            waves = F.fields(params, directions)
            U, s, _ = linalg.svd(waves, full_matrices=False)
            U = U[:, :2]
            if i == 0:
                original = U
            print(
                "finite perturbation",
                params,
                "largest sine of subspace angle",
                linalg.svdvals(U - original @ (original.conj().T @ U))[0],
                "two-mode match sines",
                linalg.svdvals(U - F.Q @ (F.Q.T @ U)),
                "third/first",
                s[2] / s[0],
                flush=True,
            )
        return
    if a.verify:
        for j, n in enumerate(a.nodes):
            off = 0.373 + 0.147 * j
            F = Forward(n, rec["parameters"], off, ng=377 + j * 4)
            print(
                "holdout",
                n,
                F.metric(p, alpha),
                "objective at zero controls",
                F.metric(np.zeros(6), 3.764389),
                flush=True,
            )
            if a.scan:
                print("holdout incidence", n, F.diagnostics(p), flush=True)
            if a.far:

                def contour(nodes, unused, eps, offset):
                    return native(rec, nodes, offset)

                tr = Trial(n, 0.01, off + 0.071, contour, K, ANGLE)
                print(
                    "independent full scattering",
                    tr.direct_check(rec["parameters"], alpha),
                    flush=True,
                )
        return
    F = Forward(a.nodes[0], rec["parameters"], 0.247)
    print("initial", F.metric(p, alpha), flush=True)
    channel_fit(F, x, rec, a)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", type=Path, default=DEFAULT)
    p.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("counterexample_outer_match_candidate.json"),
    )
    p.add_argument("--nodes", nargs="+", type=int, default=[1480])
    p.add_argument("--steps", type=int, default=7)
    p.add_argument("--verify", action="store_true")
    p.add_argument("--far", action="store_true")
    p.add_argument("--scan", action="store_true")
    p.add_argument(
        "--range-check",
        action="store_true",
        help="compare chamber response spaces for finite outer turns, width shifts and tip extensions",
    )
    main(p.parse_args())
