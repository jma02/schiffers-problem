"""Place ordinary material over every exponential-curvature decay endpoint."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, optimize, stats
from counterexample_combined_layer_check import Boundary, Scattering, grid, matrix_block
from counterexample_exponential_curvature_insert import (
    curvature_coefficients,
    profile_from_spectrum,
    tune,
)


def contours(n, parameters, ripple, offset=0.271):
    delta = (5.25 * ripple) ** 0.25
    angle = grid(n, offset)
    ca, sa = np.cos(angle), np.sin(angle)
    norm = (ca**8 + sa**8) ** 0.125
    radii = ca / norm
    angles = sa / norm
    walls = []
    for j in range(2):
        low, high, width, turn = parameters[j::2]
        r = (low + (high - low) * (1 + radii) / 2) / delta
        theta = 3 * np.pi / 16 + j * np.pi + turn + width * angles
        walls.append(Boundary(r * np.exp(1j * theta)))
    return walls


def matrix(bodies, k):
    return np.block(
        [[matrix_block(c.points, b, k, c is b) for b in bodies] for c in bodies]
    )


def far_matrix(bodies, k, theta):
    direction = np.exp(-1j * theta[:, None])
    return np.column_stack(
        [
            0.25
            * k
            * np.exp(-1j * k * (direction * b.points).real)
            * (1 + (direction * b.normal).real)
            * b.weight
            for b in bodies
        ]
    )


def plane(k, z, incidence):
    return np.exp(1j * k * (z[:, None] * np.exp(-1j * incidence)).real)


def norm(fields):
    return np.sqrt(np.mean(abs(fields) ** 2, axis=0))


class Trial:
    def __init__(
        self,
        nodes=180,
        ripple=0.01,
        offset=0.271,
        native=contours,
        fixed_k=None,
        orientation=0.0,
    ):
        self.n = nodes
        self.eps = ripple
        self.offset = offset
        pars, _ = tune(ripple, 30)
        original, a, b, c, d = pars
        self.k = original if fixed_k is None else fixed_k
        self.transform = original / self.k * np.exp(1j * orientation)
        self.native = native
        self.spec = curvature_coefficients(ripple, a, b, c, d)
        self.central = Boundary(self.wall(grid(112, offset + 0.013)))
        self.guard = 1.84 / self.k * np.exp(1j * grid(257, offset + 0.42))
        self.observation = grid(257, offset + 0.18)

    def wall(self, theta):
        return self.transform * profile_from_spectrum(theta, self.spec)

    def solve(self, params, incidence, complex_loss=False, fields=False):
        walls = self.native(self.n, params, self.eps, self.offset)
        k = self.k
        native = matrix(walls, k)
        native_factor = linalg.lu_factor(native)
        z = np.concatenate([c.points for c in walls])
        density = linalg.lu_solve(native_factor, -plane(k, z, incidence))
        guard = (
            plane(k, self.guard, incidence)
            + np.column_stack([matrix_block(self.guard, c, k) for c in walls]) @ density
        )
        e = np.mean(abs(guard) ** 2, axis=0)
        p = abs(np.mean(guard**2, axis=0))
        rank = np.sqrt(np.maximum(0, (e - p) / (e + p)))
        w = self.central.points
        native_on_wall = np.column_stack([matrix_block(w, c, k) for c in walls])
        trace = plane(k, w, incidence) + native_on_wall @ density
        lift = linalg.lu_solve(
            native_factor,
            np.vstack([matrix_block(c.points, self.central, k) for c in walls]),
        )
        correction = linalg.solve(
            matrix_block(w, self.central, k, True) - native_on_wall @ lift, -trace
        )
        native_far = far_matrix(walls, k, self.observation)
        induced = (
            far_matrix([self.central], k, self.observation) - native_far @ lift
        ) @ correction
        native_pattern = native_far @ density
        if fields:
            return induced, native_pattern, trace, guard
        normalization = norm(native_pattern)
        if complex_loss:
            f = induced[:, 0] / normalization[0] / np.sqrt(len(induced))
            return np.r_[
                f.real,
                f.imag,
                0.12 * min(0.0, np.sqrt(e[0]) - 0.6),
                0.08 * min(0.0, rank[0] - 0.14),
            ]
        relative = norm(induced) / normalization
        return np.column_stack([relative, norm(trace), np.sqrt(e), rank, norm(induced)])

    def direct_check(self, params, alpha):
        bodies = self.native(self.n, params, self.eps, self.offset)
        base = Scattering(bodies, self.k, alpha)
        central = Boundary(self.wall(grid(246, self.offset + 0.13)))
        trace = base.total(central.points)
        rhs = np.r_[np.zeros(len(bodies) * self.n), -trace]
        new = Scattering(bodies + [central], self.k, alpha, rhs)
        obs = grid(1201, 0.349)
        far = base.far(obs)
        df = new.far(obs, new.difference_densities)
        bulk = base.total(1.84 / self.k * np.exp(1j * grid(733, 0.117)))
        s = linalg.svdvals(np.vstack((bulk.real, bulk.imag)))
        return dict(
            nodes=self.n,
            k=self.k,
            relative_far_rms=norm(df) / norm(far),
            absolute_far_rms=norm(df),
            wall_rms=norm(base.total(self.wall(grid(743, 0.138)))),
            interior_rms=norm(bulk),
            rank=s[1] / s[0],
            direct_crosscheck=max(abs(df - (new.far(obs) - far))),
        )


# Ranges keep both fluid slots open and the four endpoint boxes in material.
LOW = np.array([0.53, 0.53, 1.39, 1.39, 1.14, 1.14, -0.03, -0.03])
HIGH = np.array([0.73, 0.73, 2.50, 2.50, 1.43, 1.43, 0.03, 0.03])


def scan(output, nodes=164, count=32, steps=22):
    tr = Trial(nodes)
    grid_inc = grid(40, 0.237)
    best = None
    samples = stats.qmc.Halton(8, scramble=True, seed=71).random(count)
    for sample in samples:
        params = LOW + (HIGH - LOW) * sample
        result = tr.solve(params, grid_inc)
        good = (result[:, 2] > 0.50) & (result[:, 3] > 0.19)
        if good.any():
            q = np.argmin(np.where(good, result[:, 0], np.inf))
            if best is None or result[q, 0] < best[0]:
                best = (result[q, 0], params, grid_inc[q])
    if best is None:
        raise RuntimeError("No illuminated chamber in the sampled geometries")

    def residual(x):
        vals = tr.solve(x[:8], np.array([x[-1]]))[0]
        return vals[0] + 3 * max(0, 0.52 - vals[2]) + 2 * max(0, 0.20 - vals[3])

    x0 = np.r_[best[1], best[2]]
    result = optimize.minimize(
        residual,
        x0,
        method="Nelder-Mead",
        bounds=list(zip(LOW, HIGH)) + [(0, 2 * np.pi)],
        options={"maxiter": steps, "xatol": 1e-8, "fatol": 1e-8},
    )
    x = result.x
    record = dict(
        parameters=x[:-1].tolist(),
        incidence=x[-1],
        ripple=tr.eps,
        training_nodes=nodes,
        training=tr.solve(x[:8], x[[-1]])[0].tolist(),
    )
    output.write_text(json.dumps(record, indent=2) + "\n")
    print(record, flush=True)


def certify(record):
    from counterexample_exponential_end_access import endpoint_box
    from mpmath import iv

    interval = iv.mpf
    p = [interval(str(v)) for v in record["parameters"]]
    for j in range(4):
        z, _ = endpoint_box(j, orientation="0", scale="1")
        i = j // 2
        lo, hi, width, turn = p[i::2]
        center = 3 * iv.pi / 16 + i * iv.pi + turn
        d = iv.mpc(iv.cos(center), -iv.sin(center)) * z
        angle = iv.atan2(d.imag, d.real)
        r = (interval("5.25") * interval(".01")) ** (interval(1) / 4) * abs(z)
        level = ((2 * r - hi - lo) / (hi - lo)) ** 8 + (angle / width) ** 8
        assert level < 1
        print(
            "endpoint", j, "inside sector", i, "level upper", float(level.b), flush=True
        )
    # Same fixed design in scaled coordinates contains the small-ripple limiting endpoints.
    for j in range(4):
        i = j // 2
        lo, hi, width, turn = p[i::2]
        angle = (-1 if j % 2 == 0 else 1) * iv.pi / 4 - turn
        r = interval([".80", "1.095"])
        level = ((2 * r - hi - lo) / (hi - lo)) ** 8 + (angle / width) ** 8
        assert level < 1
        print("limiting endpoint", j, "level upper", float(level.b), flush=True)
    assert p[4] + p[5] + abs(p[6] - p[7]) < iv.pi


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--record",
        type=Path,
        default=Path(__file__).with_name("counterexample_expanding_sectors.json"),
    )
    ap.add_argument("--search", action="store_true")
    ap.add_argument("--design-nodes", type=int, default=164)
    ap.add_argument("--count", type=int, default=32)
    ap.add_argument("--steps", type=int, default=22)
    ap.add_argument("--certify", action="store_true")
    ap.add_argument("--nodes", nargs="*", type=int, default=[])
    args = ap.parse_args()
    if args.search:
        scan(args.record, args.design_nodes, args.count, args.steps)
    record = json.loads(args.record.read_text())
    if args.certify:
        certify(record)
    for i, n in enumerate(args.nodes):
        tr = Trial(n, record["ripple"], 0.318 + 0.112 * i)
        print(tr.direct_check(record["parameters"], record["incidence"]), flush=True)
