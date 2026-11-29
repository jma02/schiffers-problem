"""Control the inner faces and the unprotected radial interval of two solid sectors."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import linalg, optimize
from counterexample_combined_layer_check import Boundary, grid, matrix_block
from counterexample_implicit_oval_passages import (
    central_radius,
    eigenfrequency,
    sheet_apertures,
    sheet_layout,
)
from counterexample_protected_sector_shape_control import single_block, tangential

INNER = 1.771267921197018
CAP = 1.858
WIDTH = CAP - INNER


def inner_cut(r):
    y = np.clip((r - INNER) / WIDTH, 0, 1)
    s = np.clip((y - 0.8) / 0.2, 0, 1)
    tail = 0.2 * (0.5 - s + 7 * s**5 - 14 * s**6 + 10 * s**7 - 2.5 * s**8) / 0.9
    return np.where(y <= 0.8, 1 - y / 0.9, np.where(y < 1, tail, 0))


def coord(t, idx):
    ax, cen, wide, half, mid, mh, end, eh = sheet_layout(INNER, 21)[idx]
    a = np.cos(t)
    b = np.sin(t)
    norm = (a**80 + b**80) ** (1 / 80)
    r = cen + wide * a / norm
    ax, half = sheet_apertures(r, ax, half, mid, mh, end, eh)
    y = b / norm
    return r, np.pi + ax + half * y, y


def nodes(n, offset, idx, balanced):
    if not balanced:
        return grid(n, offset)
    number = 32 * n
    t = grid(number)
    r, theta, y = coord(t, idx)
    z = r * np.exp(1j * theta)
    m = np.fft.fftfreq(number, 1 / number)
    d = np.fft.ifft(1j * m * np.fft.fft(z))
    dd = np.fft.ifft(-m * m * np.fft.fft(z))
    speed = abs(d)
    rate = speed * (1 + 2.4 * np.exp(-(((r - 2.45) / 1.55) ** 4))) + 0.45 * np.sqrt(
        (dd / d).imag ** 2 + 0.15**2
    )
    # Allocate points to the two smooth radial transitions as well as corners.
    dr = (d * np.exp(-1j * theta)).real
    rate += abs(dr) * 5 * np.exp(-(((r - 1.813) / 0.065) ** 4))
    arc = np.r_[0, np.cumsum((rate + np.roll(rate, -1)) / 2)]
    return np.interp((np.arange(n) + offset) * arc[-1] / n, arc, np.r_[t, 2 * np.pi])


class Fit:
    def __init__(
        self, n, degree, offset, k, balanced=True, angles=119, guard=0.8, rank=0.25
    ):
        self.k = k
        self.n = n
        self.degree = degree
        self.offset = offset
        self.guard_floor = guard
        self.rank_floor = rank
        local = [coord(nodes(n, offset, i, balanced), i) for i in range(2)]
        self.r, self.theta, self.y = [
            np.concatenate([v[j] for v in local]) for j in range(3)
        ]
        self.cut = inner_cut(self.r)
        h = np.clip((self.r - 2.085) / (3.61 - 2.085), 0, 1)
        self.bump = (4 * h * (1 - h)) ** 4
        self.width = 2 * degree + 1
        self.nparams = self.width + 3
        theta = grid(angles, 0.271 + offset)
        e = np.exp(1j * theta)
        self.samples = np.r_[central_radius(theta, True, 10000) * e, 1.84 / k * e]
        self.nt = angles
        self.cache = None
        self.ga = None

    def geometry(self, x):
        tau, spread, nose = x[self.width : self.width + 3]
        angles = (
            self.theta + self.bump * (tau + spread * self.y) + self.cut * nose * self.y
        )
        mm = np.arange(1, self.degree + 1)
        phase = angles[:, None] * mm
        B = np.column_stack((np.ones(len(angles)), np.cos(phase), np.sin(phase)))
        Bt = np.column_stack(
            (np.zeros(len(angles)), -mm * np.sin(phase), mm * np.cos(phase))
        )
        lower, upper = -0.36, 0.071
        mid = (upper + lower) / 2
        half = (upper - lower) / 2
        sat = np.tanh(B @ x[: self.width] / half + np.arctanh(-mid / half))
        d = mid + half * sat
        r = self.r + self.cut * d
        direction = np.exp(1j * angles)
        z = r * direction
        vr = (direction * self.cut * (1 - sat**2))[:, None] * B
        gt = np.column_stack((self.bump, self.bump * self.y, self.cut * self.y))
        vg = (direction * (self.cut * (1 - sat**2) * (Bt @ x[: self.width]) + 1j * r))[
            :, None
        ] * gt
        return z, np.column_stack((vr, vg))

    def factor(self, x):
        if self.ga is not None and np.array_equal(x, self.ga):
            return
        self.ga = x.copy()
        self.cache = None
        self.z, self.vel = self.geometry(x)
        self.curves = [Boundary(z) for z in np.split(self.z, 2)]
        k = self.k
        self.M = np.block(
            [
                [matrix_block(c.points, b, k, c is b) for b in self.curves]
                for c in self.curves
            ]
        )
        self.lu = linalg.lu_factor(self.M, check_finite=False)
        self.obs = np.column_stack(
            [matrix_block(self.samples, c, k) for c in self.curves]
        )

    def plane(self, y, derivative=False):
        x = y[:-1]
        alpha = y[-1]
        self.factor(x)
        dir = np.exp(-1j * alpha)
        k = self.k
        inc = np.exp(1j * k * (self.z * dir).real)
        inc_obs = np.exp(1j * k * (self.samples * dir).real)
        mu = linalg.lu_solve(self.lu, -inc, check_finite=False)
        u = inc_obs + self.obs @ mu
        w, g = np.split(u, 2)
        e = np.mean(abs(g) ** 2)
        p = np.mean(g * g)
        am = np.sqrt(e)
        rank = np.sqrt((e - abs(p)) / (e + abs(p)))
        n = self.nt
        if not derivative:
            return w, g, am, rank
        S = np.block(
            [[single_block(c, b, k, c is b) for b in self.curves] for c in self.curves]
        )
        weights = np.concatenate([c.weight for c in self.curves])
        normal = np.concatenate([c.normal for c in self.curves])
        K = self.M + 1j * k * S
        K[np.diag_indices(len(weights))] -= 0.5
        du = K.T @ (weights * mu) / weights
        second = tangential(S @ tangential(mu, self.curves), self.curves) + k * k * (
            normal.real * (S @ (normal.real * mu))
            + normal.imag * (S @ (normal.imag * mu))
        )
        con = 1j * k * (normal * dir).real * inc + second - 1j * k * (du - 0.5 * mu)
        data = -con[:, None] * (normal.conj()[:, None] * self.vel).real
        data = np.column_stack((data, -1j * k * (self.z * dir).imag * inc))
        dm = linalg.lu_solve(self.lu, data, check_finite=False)
        out = self.obs @ dm
        out[:, -1] += 1j * k * (self.samples * dir).imag * inc_obs
        dw, dg = np.split(out, 2)
        de = 2 * (g.conj()[:, None] * dg).real.mean(axis=0)
        dp = 2 * (p.conj() / abs(p) * (g[:, None] * dg).mean(axis=0)).real
        da = de / (2 * am)
        dr = ((de - dp) - rank**2 * (de + dp)) / (2 * rank * (e + abs(p)))
        dw = dw / am - w[:, None] * da / am**2
        return np.vstack(
            (
                dw.real / np.sqrt(n),
                dw.imag / np.sqrt(n),
                4 * (am < self.guard_floor) * da,
                4 * (rank < self.rank_floor) * dr,
            )
        )

    def evaluate(self, y):
        w, g, am, rank = self.plane(y)
        w = w / am / np.sqrt(len(w))
        return np.r_[
            w.real,
            w.imag,
            4 * min(0, am - self.guard_floor),
            4 * min(0, rank - self.rank_floor),
        ]

    def metrics(self, y):
        w, g, am, rank = self.plane(y)
        rms = np.mean(abs(w) ** 2) ** 0.5
        return dict(
            rms=float(rms),
            peak=float(max(abs(w))),
            guard=float(am),
            rank=float(rank),
            relative=float(rms / am),
        )


def native_boundaries(record, n, offset=0.219, balanced=False):
    """Rebuild the two ordinary sound-soft bodies for a separate forward solve."""
    model = Fit(n, record["degree"], offset, record["k"], balanced)
    z, _ = model.geometry(np.array(record["x"][:-1]))
    return [Boundary(b) for b in np.split(z, 2)]


def main(a):
    k = eigenfrequency(10, True, 10000)
    model = Fit(a.nodes[0], a.degree, 0.249, k, not a.raw, guard=a.guard, rank=a.rank)
    if a.input:
        rec = json.loads(a.input.read_text())
        old = np.array(rec["x"])
        old_deg = rec["degree"]
        y = np.zeros(model.nparams + 1)
        d = min(a.degree, old_deg)
        y[: 1 + d] = old[: 1 + d]
        y[1 + a.degree : 1 + a.degree + d] = old[1 + old_deg : 1 + old_deg + d]
        y[-4:] = old[-4:]
    else:
        y = np.zeros(model.nparams + 1)
        y[-1] = 4.062373825402876
    if a.verify:
        for i, n in enumerate(a.nodes):
            f = Fit(n, a.degree, 0.371 + 0.142 * i, k, not a.raw, angles=659 + 30 * i)
            print("fixed geometry", n, f.metrics(y), flush=True)
        return
    print("initial", model.metrics(y), flush=True)
    if a.test:
        v = np.random.default_rng(39).normal(size=len(y))
        v /= np.linalg.norm(v)
        jac = model.plane(y, True)
        step = 3e-6
        fd = (model.evaluate(y + step * v) - model.evaluate(y - step * v)) / (2 * step)
        print(
            "relative FD difference",
            np.linalg.norm(fd - jac @ v) / np.linalg.norm(fd),
            flush=True,
        )
    bounds = np.r_[np.full(model.width, 0.75), 0.4, 0.085, 0.32, 2 * np.pi]
    lb = -bounds
    lb[-2] = -0.12
    best = np.inf
    calls = 0

    def objective(q):
        nonlocal best, calls
        val = model.evaluate(q)
        score = np.linalg.norm(val)
        calls += 1
        if score < best:
            best = score
            met = model.metrics(q)
            a.output.write_text(
                json.dumps(
                    dict(
                        k=k,
                        inner=INNER,
                        degree=a.degree,
                        x=q.tolist(),
                        training_nodes=a.nodes[0],
                        training=met,
                    ),
                    indent=2,
                )
                + "\n"
            )
            if calls < 5 or calls % 7 == 0:
                print("accepted", calls, met, flush=True)
        return val

    opt = optimize.least_squares(
        objective,
        y,
        jac=lambda q: model.plane(q, True),
        bounds=(lb, bounds),
        max_nfev=a.steps,
        ftol=1e-9,
        gtol=1e-9,
        xtol=1e-10,
    )
    print("terminal", opt.nfev, model.metrics(opt.x), flush=True)


if __name__ == "__main__":
    ps = argparse.ArgumentParser(description=__doc__)
    ps.add_argument("--nodes", nargs="+", type=int, default=[480])
    ps.add_argument("--steps", type=int, default=24)
    ps.add_argument("--degree", type=int, default=3)
    ps.add_argument("--input", type=Path)
    ps.add_argument("--output", type=Path)
    ps.add_argument("--guard", type=float, default=0.8)
    ps.add_argument("--rank", type=float, default=0.25)
    ps.add_argument("--verify", action="store_true")
    ps.add_argument("--test", action="store_true")
    ps.add_argument("--raw", action="store_true")
    main(ps.parse_args())
