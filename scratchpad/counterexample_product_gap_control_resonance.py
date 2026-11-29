"""Tune a tenfold corrugated common chamber and drive its two protected passages."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import linalg, optimize, special
from counterexample_product_gap_control import Fit, INNER, WIDTH, nodes
from counterexample_combined_layer_check import Boundary, grid
from counterexample_implicit_oval_passages import (
    eigenfrequency,
    central_radius,
    sheet_layout,
    sheet_apertures,
)
from counterexample_offset_open_rings import transition


def mean_radius(k, amplitude, sidebands):
    m = 1 + 10 * np.arange(-sidebands, sidebands + 1)
    v = abs(m)
    theta = grid(512)
    inner = central_radius(theta, True, 10000)
    phase = np.exp(1j * m * theta[:, None])
    test = phase.conj().T / len(theta)
    sj = special.jv(v, k * 1.52)
    sy = special.yv(v, k)

    def block(r):
        return np.column_stack(
            (
                test @ (phase * special.jv(v, k * r[:, None]) / sj),
                test @ (phase * special.yv(v, k * r[:, None]) / sy),
            )
        ).real

    fixed = block(inner)
    row = sidebands + len(m)
    col = sidebands

    def folded(R):
        A = np.vstack((fixed, block(R + amplitude * np.cos(10 * theta))))
        keep = np.arange(len(A)) != col
        rows = np.arange(len(A)) != row
        u = np.ones(len(A))
        u[keep] = linalg.solve(A[np.ix_(rows, keep)], -A[rows, col])
        return A[row] @ u

    return optimize.brentq(folded, 1.807, 1.853, xtol=1e-14)


def taper(r):
    y = np.clip((r - INNER) / WIDTH, 0, 1)
    s = np.clip((y - 0.95) / 0.05, 0, 1)
    b = 0.05 * (0.5 - s + 7 * s**5 - 14 * s**6 + 10 * s**7 - 2.5 * s**8) / 0.975
    return np.where(y <= 0.95, 1 - y / 0.975, np.where(y < 1, b, 0))


class Tuned(Fit):
    def __init__(self, n, offset, k, R, A, balanced, nt=127, guard=0.8, rank=0.25):
        super().__init__(n, 1, offset, k, balanced, nt, guard, rank)
        self.A = A
        self.R = R
        self.nparams = 6
        # A broad exact inner face gives every nontrivial rotational subgroup
        # the same corrugated common chamber. Its smooth joins lie below 1.86.
        j = slice(n, 2 * n)
        t = nodes(n, offset, 1, balanced)
        y = self.y[j]
        old = self.r[j]
        mask = np.cos(t) < 0
        r = np.where(mask, INNER + transition(abs(y), 0.90, 0.98) * (old - INNER), old)
        axis, _, _, half, mid, mh, end, eh = sheet_layout(INNER, 21)[1]
        axis, span = sheet_apertures(r, axis, half, mid, mh, end, eh)
        self.r[j] = r
        self.theta[j] = np.pi + axis + span * y
        self.cut = taper(self.r)
        side = np.repeat([1, -1], n)
        self.turn = np.column_stack(
            (
                self.cut,
                self.cut * self.y,
                self.cut * side * self.y,
                self.bump,
                self.bump * self.y,
                self.bump * side * self.y,
            )
        )

    def geometry(self, x):
        theta = self.theta + self.turn @ x
        f = self.R - INNER + self.A * np.cos(10 * theta)
        r = self.r + self.cut * f
        d = np.exp(1j * theta)
        z = r * d
        V = (d * (-10 * self.cut * self.A * np.sin(10 * theta) + 1j * r))[
            :, None
        ] * self.turn
        return z, V


def native_boundaries(record, n, offset=0.219, balanced=False):
    M = Tuned(
        n, offset, record["k"], record["mean_radius"], record["amplitude"], balanced
    )
    z, _ = M.geometry(np.array(record["x"][:-1]))
    return [Boundary(b) for b in np.split(z, 2)]


def main(a):
    k = eigenfrequency(10, True, 10000)
    R = mean_radius(k, a.amplitude, 6)
    print(
        "annulus mean at three cutoffs",
        [mean_radius(k, a.amplitude, i) for i in [3, 5, 7]],
        flush=True,
    )
    x = np.zeros(7)
    if a.input:
        rec = json.loads(a.input.read_text())
        x = np.array(rec["x"])
        R = rec["mean_radius"]
        a.amplitude = rec["amplitude"]
    if a.verify:
        for j, n in enumerate(a.nodes):
            M = Tuned(
                n, 0.357 + 0.137 * j, k, R, a.amplitude, not a.raw, nt=857 + 4 * j
            )
            print("physical", n, M.metrics(x), flush=True)
        return
    M = Tuned(a.nodes[0], 0.241, k, R, a.amplitude, True, guard=a.guard, rank=a.rank)
    if a.scan or not a.input:
        best = None
        dirs = grid(256, 0.137)
        for nose in (0, 0.15, 0.26, 0.34, -0.06):
            for skew in (0, 0.09, -0.09):
                trial = np.array([0, nose, skew, 0, 0, 0, 0.0])
                M.factor(trial[:-1])
                incdir = np.exp(-1j * dirs)
                rho = linalg.lu_solve(
                    M.lu, -np.exp(1j * k * (M.z[:, None] * incdir).real)
                )
                u = np.exp(1j * k * (M.samples[:, None] * incdir).real) + M.obs @ rho
                w, g = np.split(u, 2)
                amp = np.mean(abs(g) ** 2, axis=0) ** 0.5
                rank = np.sqrt(
                    (amp**2 - abs(np.mean(g * g, axis=0)))
                    / (amp**2 + abs(np.mean(g * g, axis=0)))
                )
                ratio = np.mean(abs(w) ** 2, axis=0) ** 0.5 / amp
                s = (
                    ratio
                    + 3 * np.maximum(0, a.guard - amp)
                    + 3 * np.maximum(0, a.rank - rank)
                )
                j = np.argmin(s)
                if best is None or s[j] < best[0]:
                    trial[-1] = dirs[j]
                    best = (s[j], trial)
        x = best[1]
    print("start", x, M.metrics(x), flush=True)
    best = np.inf
    count = 0

    def residual(q):
        nonlocal best, count
        count += 1
        b = M.evaluate(q)
        cost = linalg.norm(b)
        if cost < best:
            best = cost
            metrics = M.metrics(q)
            a.output.write_text(
                json.dumps(
                    dict(
                        k=k,
                        inner=INNER,
                        amplitude=a.amplitude,
                        mean_radius=R,
                        x=q.tolist(),
                        training=metrics,
                    ),
                    indent=2,
                )
                + "\n"
            )
            if count < 5 or count % 8 == 0:
                print("accepted", count, metrics, flush=True)
        return b

    lo = np.array([-0.40, -0.08, -0.12, -0.48, -0.085, -0.09, -2 * np.pi])
    hi = np.array([0.40, 0.36, 0.12, 0.48, 0.085, 0.09, 2 * np.pi])
    q = optimize.least_squares(
        residual,
        x,
        jac=lambda z: M.plane(z, True),
        max_nfev=a.steps,
        bounds=(lo, hi),
        ftol=1e-9,
    )
    print("terminal", q.nfev, M.metrics(q.x), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--amplitude", type=float, default=0.010)
    p.add_argument("--guard", type=float, default=0.8)
    p.add_argument("--rank", type=float, default=0.25)
    p.add_argument("--nodes", type=int, nargs="+", default=[620])
    p.add_argument("--steps", type=int, default=28)
    p.add_argument("--output", type=Path)
    p.add_argument("--input", type=Path)
    p.add_argument("--scan", action="store_true")
    p.add_argument("--verify", action="store_true")
    p.add_argument("--raw", action="store_true")
    main(p.parse_args())
