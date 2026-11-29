"""Fit one asymmetric scatterer to the far field of its reflection.

The two real-analytic boundaries cross at exactly two points, at right angles.
The mirror fixes the incident traveling wave e^(ix). The check routine uses
independent Dirichlet solves for the two bodies and fresh observation angles.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, optimize, special

from counterexample_steered_incidence import DirichletFit, angles, kernel_derivatives


class Graph:
    def __init__(self, theta, degree, radius):
        m = np.arange(1, degree + 1)
        self.theta = theta
        self.direction = np.exp(1j * theta)
        self.radius = radius
        self.even = np.cos(theta[:, None] * m) / m**1.35
        self.skew = (
            np.column_stack([np.ones(len(theta)), self.even])
            * np.sin(theta[:, None]) ** 2
        )
        self.odd = np.sin(theta) / (1 + 1.5 * np.sin(theta) ** 2)

    def wall(self, params, flip=1):
        n = self.even.shape[1]
        signed = flip * self.odd * np.exp(self.skew @ params[n:])
        r = self.radius * np.exp(self.even @ params[:n] + signed)
        return r * self.direction, r[:, None] * np.column_stack(
            [self.even, signed[:, None] * self.skew]
        )


class Pair:
    def __init__(self, degree, radius, n):
        self.degree = degree
        self.radius = radius
        self.sources = Graph(angles(n, 0.71), degree, radius)
        self.train = Graph(angles(2 * n + 1, 0.29), degree, radius)
        # On the lower half the reflected wall lies in the physical exterior.
        self.exposed = Graph(np.pi + angles(n, 0.46) / 2, degree, radius)
        self.receivers = angles(2 * n + 2, 0.5)
        self.fraction = 0.88
        self.far_scale = np.sqrt(radius)

    def evaluate(self, params):
        src, sd = self.sources.wall(params)
        src *= self.fraction
        sd *= self.fraction
        z, zd = self.train.wall(params)
        x, xd = self.exposed.wall(params, -1)
        m, mt, ms = kernel_derivatives(
            z, self.train.direction, src, self.sources.direction
        )
        h, ht, hs = kernel_derivatives(
            x, self.exposed.direction, src, self.sources.direction
        )
        incident = np.exp(1j * z.real)
        fit = DirichletFit(m, incident)
        c = fit.density
        loads = (1j * incident * self.train.direction.real + mt @ c)[:, None] * zd + (
            ms * c
        ) @ sd
        dc = fit.derivative(loads, mt, zd, ms, sd)
        plane = np.exp(1j * x.real)
        trace = plane + h @ c
        dt = (
            (1j * plane * self.exposed.direction.real + ht @ c)[:, None] * xd
            + (hs * c) @ sd
            + h @ dc
        )
        phase = np.exp(-1j * (np.exp(-1j * self.receivers[:, None]) * src).real)
        projection = (
            np.exp(-1j * self.receivers[:, None]) * self.sources.direction
        ).real
        far = phase @ c
        df = phase @ dc + (-1j * phase * projection * c) @ sd
        odd = far - far[::-1]
        df = df - df[::-1]
        f = np.r_[trace, odd[: len(odd) // 2] / self.far_scale]
        d = np.vstack([dt, df[: len(odd) // 2] / self.far_scale])
        return np.r_[f.real, f.imag], np.vstack([d.real, d.imag])

    def fit(self, params, iterations):
        cache = {}

        def evaluate(y):
            if not np.array_equal(cache.get("params"), y):
                cache["params"] = y.copy()
                cache["value"] = self.evaluate(y)
            return cache["value"]

        limits = np.r_[np.full(self.degree, 0.36), 0.34, np.full(self.degree, 0.5)]
        opt = optimize.least_squares(
            lambda p: evaluate(p)[0],
            params,
            jac=lambda p: evaluate(p)[1],
            bounds=(-limits, limits),
            max_nfev=iterations,
            ftol=2e-9,
            xtol=2e-9,
            gtol=2e-9,
        )
        return opt.x, opt.nfev, np.count_nonzero(opt.active_mask)


def check(params, radius, count, fraction, degree):
    grid = Graph(angles(3 * count + 1, 0.32), degree, radius)
    inside = Graph(angles(count, 0.48), degree, radius)
    check_grid = Graph(angles(4 * count + 1, 0.87), degree, radius)
    wall = Graph(np.pi + angles(1024, 0.78) / 2, degree, radius)
    theta = angles(1024, 0.34)
    far = []
    errors = []
    for flip in [1, -1]:
        z = grid.wall(params, flip)[0]
        src = fraction * inside.wall(params, flip)[0]

        def kernel(x):
            return special.hankel1(0, abs(x[:, None] - src))

        c = linalg.lstsq(kernel(z), -np.exp(1j * z.real), cond=3e-14)[0]

        def total(x):
            return np.exp(1j * x.real) + kernel(x) @ c

        far.append(np.exp(-1j * (np.exp(-1j * theta[:, None]) * src).real) @ c)
        errors.append(float(max(abs(total(check_grid.wall(params, flip)[0])))))
        if flip == 1:
            trace = total(wall.wall(params, -1)[0])
            # The exact mirror match would force the full complex gradient to
            # vanish at both transverse crossings.
            corners = Graph(np.array([0.0, np.pi]), degree, radius).wall(params)[0]
            delta = corners[:, None] - src
            slope = -special.hankel1(1, abs(delta)) / abs(delta)
            dx = 1j * np.exp(1j * corners.real) + (slope * delta.real) @ c
            dy = (slope * delta.imag) @ c
            gradient = np.sqrt(abs(dx) ** 2 + abs(dy) ** 2)
    rel = np.linalg.norm(far[0] - far[1]) / np.linalg.norm(far[0])
    return dict(
        sources=count,
        far_gap=float(rel),
        exposed_rms=float(np.sqrt(np.mean(abs(trace) ** 2))),
        exposed_max=float(max(abs(trace))),
        crossing_gradients=gradient.tolist(),
        forward_max=errors,
    )


def run(args):
    rng = np.random.default_rng(args.seed)
    search = Pair(args.degree, args.radius, args.points)
    runs = []
    for j in range(args.starts):
        p = (
            np.zeros(2 * args.degree + 1)
            if j == 0
            else rng.uniform(-0.19, 0.19, 2 * args.degree + 1)
        )
        p, n, active = search.fit(p, args.iter)
        result = check(p, args.radius, 110, 0.81, args.degree)
        print("start", j, "forward", result, flush=True)
        runs.append(dict(params=p.tolist(), evals=n, active=int(active), result=result))
        if args.save:
            Path(args.save).write_text(
                json.dumps(
                    dict(degree=args.degree, radius=args.radius, runs=runs), indent=2
                )
                + "\n"
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--degree", type=int, default=5)
    p.add_argument("--radius", type=float, default=12.0)
    p.add_argument("--points", type=int, default=85)
    p.add_argument("--iter", type=int, default=75)
    p.add_argument("--starts", type=int, default=4)
    p.add_argument("--seed", type=int, default=4264)
    p.add_argument("--save")
    p.add_argument("--verify")
    args = p.parse_args()
    if args.verify:
        data = json.loads(Path(args.verify).read_text())
        best = min(data["runs"], key=lambda r: r["result"]["far_gap"])
        for n, frac in [(170, 0.85), (270, 0.89), (430, 0.92)]:
            print(
                check(
                    np.array(best["params"]), data["radius"], n, frac, data["degree"]
                ),
                flush=True,
            )
    else:
        run(args)
