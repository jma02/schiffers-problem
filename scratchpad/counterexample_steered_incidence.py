"""Steer real nested boundaries and incident dipole amplitudes to a single plane wave.

The optimization solves the inner Dirichlet problem at every trial geometry.
Use --verify to repeat two independent oversampled exterior solves for a saved pair.
Wavenumber is one. NumPy and SciPy are the only dependencies.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, optimize, special

from counterexample_bessel_to_plane import A, B

MIN_GAP = 0.9


def angles(n, shift):
    return 2 * np.pi * (np.arange(n) + shift) / n


class Graphs:
    def __init__(self, theta, degree):
        modes = np.arange(1, degree + 1)
        phase = theta[:, None] * modes
        self.basis = np.column_stack(
            [
                np.ones(len(theta)),
                np.cos(phase) / modes**1.3,
                np.sin(phase) / modes**1.3,
            ]
        )
        self.theta = theta
        self.direction = np.exp(1j * theta)

    def walls(self, p):
        n = self.basis.shape[1]
        inner = A * np.exp(self.basis @ p[:n])
        free_gap = (B - A - MIN_GAP) * np.exp(self.basis @ p[n : 2 * n])
        outer = inner + MIN_GAP + free_gap
        shape = inner[:, None] * self.basis
        inner_jac = np.column_stack([shape, np.zeros_like(shape)])
        outer_jac = np.column_stack([shape, free_gap[:, None] * self.basis])
        return (inner, inner_jac), (outer, outer_jac)


def illumination(grid, radius, t, controls):
    v, p, q = controls
    theta = grid.theta
    dipoles = np.column_stack([grid.direction, grid.direction.conjugate()])
    amplitudes = np.array([1 + 1j * v, p + 1j * q])
    weight = (1 - t) * (dipoles @ amplitudes)
    plane = t * np.exp(1j * radius * np.cos(theta))
    j = special.j1(radius)
    field = plane + j * weight
    derivative = 1j * np.cos(theta) * plane + (special.j0(radius) - j / radius) * weight
    control_jac = (
        (1 - t)
        * j[:, None]
        * np.column_stack(
            [
                1j * grid.direction,
                grid.direction.conjugate(),
                1j * grid.direction.conjugate(),
            ]
        )
    )
    return field, derivative, control_jac


def kernel_derivatives(z, target_dir, src, source_dir):
    delta = z[:, None] - src
    dist = abs(delta)
    h = special.j0(dist) + 1j * special.y0(dist)
    slope = -(special.j1(dist) + 1j * special.y1(dist)) / dist
    target = slope * (delta.conjugate() * target_dir[:, None]).real
    source = -slope * (delta.conjugate() * source_dir).real
    return h, target, source


class DirichletFit:
    """Differentiate the regularized, oversampled source fit on a moving wall."""

    def __init__(self, matrix, incident, regularization=1e-5):
        u, sigma, vh = linalg.svd(matrix, full_matrices=False, check_finite=False)
        self.v = vh.conj().T
        self.inverse = 1 / (sigma**2 + regularization**2)
        self.solution_map = (self.v * (sigma * self.inverse)) @ u.conj().T
        self.density = -self.solution_map @ incident
        self.residual = matrix @ self.density + incident

    def derivative(self, loads, target_slopes, target_vel, source_slopes, source_vel):
        adjoint = (
            target_slopes.conj().T @ (self.residual[:, None] * target_vel)
            + (source_slopes.conj().T @ self.residual)[:, None] * source_vel
        )
        result = -self.solution_map @ loads
        result[:, : adjoint.shape[1]] -= (self.v * self.inverse) @ (
            self.v.conj().T @ adjoint
        )
        return result


class Search:
    def __init__(self, degree, n, fraction=0.79):
        self.degree = degree
        self.fraction = fraction
        self.targets = Graphs(angles(2 * n + 1, 0.27), degree)
        self.sources = Graphs(angles(n, 0.63), degree)
        self.test = Graphs(angles(2 * n + 1, 0.38), degree)

    def evaluate(self, params, t):
        inner, d_inner = self.targets.walls(params)[0]
        source, d_source = self.sources.walls(params)[0]
        outer, d_outer = self.test.walls(params)[1]
        src = self.fraction * source * self.sources.direction
        d_src = self.fraction * d_source
        targets = inner * self.targets.direction
        outside = outer * self.test.direction
        controls = params[-3:]
        incident, dr, dc = illumination(self.targets, inner, t, controls)
        plane, dr_out, dc_out = illumination(self.test, outer, t, controls)
        h, ht, hs = kernel_derivatives(
            targets, self.targets.direction, src, self.sources.direction
        )
        outer_h, ot, os = kernel_derivatives(
            outside, self.test.direction, src, self.sources.direction
        )
        fit = DirichletFit(h, incident)
        density = fit.density
        # Differentiate the same collocation equations, including motion of every source.
        loads = (dr + ht @ density)[:, None] * d_inner + (hs * density) @ d_src
        d_density = fit.derivative(np.column_stack([loads, dc]), ht, d_inner, hs, d_src)
        field = plane + outer_h @ density
        shape = (dr_out + ot @ density)[:, None] * d_outer + (os * density) @ d_src
        jac = np.column_stack([shape, dc_out]) + outer_h @ d_density
        return np.r_[field.real, field.imag], np.vstack([jac.real, jac.imag])

    def fit(self, params, t, iterations):
        cache = {}

        def both(y):
            if not np.array_equal(y, cache.get("params")):
                cache["params"] = y.copy()
                cache["value"] = self.evaluate(y, t)
            return cache["value"]

        n = 2 * self.degree + 1
        limits = np.r_[
            0.30, np.full(n - 1, 0.45), 0.65, np.full(n - 1, 0.7), 1.0, 1.0, 1.0
        ]
        result = optimize.least_squares(
            lambda y: both(y)[0],
            params,
            jac=lambda y: both(y)[1],
            bounds=(-limits, limits),
            x_scale=1.0,
            max_nfev=iterations,
            ftol=2e-9,
            xtol=2e-9,
            gtol=2e-9,
        )
        return result.x, result.nfev, np.count_nonzero(result.active_mask)


def verify(params, degree, count, fraction):
    inside = Graphs(angles(count, 0.18), degree)
    train = Graphs(angles(3 * count + 1, 0.42), degree)
    test = Graphs(angles(4 * count + 1, 0.69), degree)
    theta = angles(1024, 0.17)
    far = []
    wall_error = []
    for index in [0, 1]:

        def surface(g):
            return g.walls(params)[index][0] * g.direction

        src = fraction * surface(inside)

        def matrix(z):
            return special.hankel1(0, abs(z[:, None] - src))

        z = surface(train)
        c = linalg.lstsq(matrix(z), -np.exp(1j * z.real), cond=3e-14)[0]
        z = surface(test)
        wall_error.append(float(max(abs(np.exp(1j * z.real) + matrix(z) @ c))))
        if index == 0:
            wall = test.walls(params)[1][0] * test.direction
            native = np.exp(1j * wall.real) + matrix(wall) @ c
        far.append(np.exp(-1j * (np.exp(-1j * theta[:, None]) * src).real) @ c)
    relative = np.linalg.norm(far[0] - far[1]) / max(map(np.linalg.norm, far))
    return dict(
        sources=count,
        relative_far=float(relative),
        native_rms=float(np.sqrt(np.mean(abs(native) ** 2))),
        native_max=float(max(abs(native))),
        forward_wall_max=wall_error,
    )


def run(args):
    rng = np.random.default_rng(args.seed)
    search = Search(args.degree, args.points)
    n = 2 * args.degree + 1
    summaries = []
    for trial in range(args.starts):
        params = np.zeros(2 * n + 3)
        if trial:
            params[-3:] = rng.uniform(-0.72, 0.72, 3)
            params[[0, n]] = rng.uniform(-0.045, 0.045, 2)
        history = []
        for t in args.levels:
            params, used, active = search.fit(params, t, args.iter)
            values = search.evaluate(params, t)[0]
            rms = float(np.linalg.norm(values) / np.sqrt(len(values) / 2))
            history.append([t, rms, int(used), int(active)])
        result = verify(params, args.degree, 100, 0.79)
        print(
            trial,
            "history",
            [(t, round(v, 6)) for t, v, _, _ in history],
            "forward",
            result,
            flush=True,
        )
        summaries.append(
            dict(trial=trial, params=params.tolist(), history=history, check=result)
        )
        if args.save:
            Path(args.save).write_text(
                json.dumps(dict(degree=args.degree, runs=summaries), indent=2) + "\n"
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=4)
    parser.add_argument("--points", type=int, default=56)
    parser.add_argument("--iter", type=int, default=50)
    parser.add_argument("--starts", type=int, default=3)
    parser.add_argument("--seed", type=int, default=1936)
    parser.add_argument(
        "--levels",
        type=float,
        nargs="+",
        default=[0.025, 0.07, 0.15, 0.27, 0.43, 0.62, 0.82, 1.0],
    )
    parser.add_argument("--save")
    parser.add_argument("--verify")
    args = parser.parse_args()
    if args.verify:
        data = json.loads(Path(args.verify).read_text())
        best = min(data["runs"], key=lambda run: run["check"]["native_rms"])
        for count, fraction in [(150, 0.85), (240, 0.89), (340, 0.91)]:
            print(
                verify(np.array(best["params"]), data["degree"], count, fraction),
                flush=True,
            )
    else:
        if args.levels[-1] != 1.0 or min(args.levels) < 0 or max(args.levels) > 1:
            parser.error(
                "levels must lie in [0,1] and end at the exact traveling plane wave"
            )
        run(args)
