"""Control the two protected sectors on their inner faces under one fixed plane wave."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import interpolate, linalg, optimize, signal, special
from counterexample_combined_layer_check import Boundary, grid, matrix_block, outgoing
from counterexample_offset_open_rings import (
    dipole_frequency,
    native_curves,
    protected_layout,
    radial,
    sector_angles,
)


def single_block(target, source, k, same=False):
    dist = abs(target.points[:, None] - source.points)
    if same:
        np.fill_diagonal(dist, 1.0)
    phi = 0.25j * outgoing(0, k * dist)
    if not same:
        return phi * source.weight
    n = len(source.points)
    idx = (np.arange(n)[:, None] - np.arange(n)) % n
    modes = abs(np.fft.fftfreq(n, 1 / n))
    weights = np.zeros(n)
    weights[1:] = -1 / modes[1:]
    weights = 2 * np.pi * np.fft.ifft(weights).real
    sin = (2 * np.sin(np.pi * np.arange(n) / n)) ** 2
    sin[0] = 1
    singular = -special.j0(k * dist) / (4 * np.pi)
    np.fill_diagonal(singular, -1 / (4 * np.pi))
    smooth = phi - singular * np.log(sin[idx])
    np.fill_diagonal(
        smooth, 0.25j - (np.euler_gamma + np.log(k * source.speed / 2)) / (2 * np.pi)
    )
    return smooth * source.weight + weights[idx] * singular * source.speed


def tangential(u, curves):
    values = []
    i = 0
    for c in curves:
        n = len(c.points)
        m = np.fft.fftfreq(n, 1 / n)
        values.append(np.fft.ifft(1j * m * np.fft.fft(u[i : i + n])) / c.speed)
        i += n
    return np.concatenate(values)


def basis(t, degree):
    phase = t[:, None] * np.arange(1, degree + 1)
    return np.column_stack((np.ones(len(t)), np.cos(phase), np.sin(phase)))


def source_curves(n, offset, cluster=False):
    layout = protected_layout(1.8, 21, 0.21)
    if offset == 0.219 and not cluster:
        return native_curves(n, layout, 24, 0)
    t = grid(n, offset)
    if cluster:
        t += 0.71 * np.sin(t)
    a = np.cos(t)
    b = np.sin(t)
    level = (a**24 + b**24) ** (1 / 24)
    result = []
    for (
        slot,
        center,
        width,
        half_angle,
        end_slot,
        end_half,
        outer_slot,
        outer_half,
    ) in layout:
        r = center + width * a / level
        axis, half = sector_angles(
            r, slot, half_angle, end_slot, end_half, outer_slot, outer_half
        )
        result.append(Boundary(r * np.exp(1j * (np.pi + axis + half * b / level))))
    return result


class ShapeFit:
    def __init__(
        self,
        n,
        degree,
        k,
        alpha,
        guards,
        samples=113,
        offset=0.219,
        near=False,
        nose=0.0,
        wide=False,
        retwist=False,
        balanced=False,
        quad=1,
        tips=0.004,
    ):
        self.balanced = balanced
        self.offset = offset
        self.quad = quad
        self.tips = tips
        self.orig = source_curves(
            12 * n if balanced else n, offset, retwist and not balanced
        )
        self.n = n
        self.degree = degree
        self.k = k
        self.alpha = alpha
        self.guards = guards
        z = np.concatenate([c.points for c in self.orig])
        self.r = abs(z)
        self.rad = z / self.r
        p = np.clip((self.r - 1.8) / 0.32, 0, 1)
        self.cut = (1 - p) ** 4 * (1 + 4 * p + 10 * p**2 + 20 * p**3)
        self.nose = nose
        self.wide = wide
        self.retwist = retwist
        self.initial_ray = self.rad.copy()
        self.turn = 0.0
        if nose:
            p = np.clip((self.r - 1.93) / 0.19, 0, 1)
            self.cut = (1 - p) ** 4 * (1 + 4 * p + 10 * p**2 + 20 * p**3)
            args = protected_layout(1.8, 21, 0.21)
            turns = []
            for ix, (c, row) in enumerate(zip(self.orig, args)):
                slot, _, _, half, *_ = row
                y = np.angle(-c.points * np.exp(-1j * slot)) / half
                if wide:
                    center = np.deg2rad([60, 240][ix])
                    target_half = np.deg2rad([20, 160][ix]) - 0.21
                    center_delta = np.angle(np.exp(1j * (center - (np.pi + slot))))
                    turns.append(
                        center_delta
                        + target_half * np.tanh(2 * y) / np.tanh(2)
                        - half * y
                    )
                else:
                    turns.append(np.deg2rad(20) + (0.21 - 0.025) * y)
            self.turn = np.concatenate(turns)
            self.rad = self.rad * np.exp(
                1j * (self.turn if retwist else self.cut * self.turn)
            )
        self.B = basis(np.angle(self.rad), degree)
        self.near = near
        t = grid(samples, 0.249 if offset == 0.219 else 0.837)
        e = np.exp(1j * t)
        self.sample = np.r_[radial(e).real * e, 1.84 / k * e]
        self.nobs = len(t)
        self.last = None

    def update(self, x):
        if self.last is not None and np.array_equal(self.last, x):
            return
        self.last = x.copy()
        self.J = None
        # The upper displacement and the slope of the radial cutoff make the
        # radial map strictly increasing. Negative displacements help this bound.
        up = 0.065 if self.nose else 0.12
        low = radial(self.rad).real + 0.012 - 1.8 if self.near else -0.35
        mid = (up + low) / 2
        half = (up - low) / 2
        t = np.tanh(self.B @ x / half + np.arctanh(-mid / half))
        f = mid + half * t
        share = (
            np.exp(-self.nose * (1 + np.cos(9 * np.angle(self.rad))))
            if self.nose
            else np.zeros(len(t))
        )
        f = (1 - share) * f + share * (radial(self.rad).real + self.tips - 1.8)
        dz = self.cut * f
        self.dr = (self.cut * (1 - share) * (1 - t * t))[:, None] * self.B
        rnew = self.r + dz
        if self.retwist:
            p = np.clip((rnew - 1.11) / 0.55, 0, 1)
            gate = (1 - p) ** 4 * (1 + 4 * p + 10 * p**2 + 20 * p**3)
            dg = -140 * p**3 * (1 - p) ** 3 / 0.55
            ray = self.initial_ray * np.exp(1j * gate * self.turn)
            self.velocity = ray * (1 + 1j * rnew * dg * self.turn)
        else:
            ray = self.rad
            self.velocity = ray
        points = rnew * ray
        self.displacement = dz
        if self.balanced:
            values = []
            for z, vel, dr in zip(
                np.split(points, 2), np.split(self.velocity, 2), np.split(self.dr, 2)
            ):
                count = len(z)
                m = np.fft.fftfreq(count, 1 / count)
                sp = np.fft.fft(z)
                first = np.fft.ifft(1j * m * sp)
                second = np.fft.ifft(-m * m * sp)
                mon = abs(first) * (
                    1 + 2 * np.exp(-(((abs(z) - 1.35) / 0.75) ** 4))
                ) + 0.6 * np.sqrt((second / first).imag ** 2 + 0.02**2)
                arc = np.r_[0, np.cumsum((mon + np.roll(mon, -1)) * 0.5)]
                idx = np.interp(
                    (np.arange(self.n) + self.offset) % self.n * arc[-1] / self.n,
                    arc,
                    np.arange(count + 1),
                )
                channel = np.column_stack([z, vel, dr])
                ext = np.concatenate((channel, channel[:1]))
                values.append(
                    interpolate.CubicSpline(
                        np.arange(count + 1), ext, axis=0, bc_type="periodic"
                    )(idx)
                )
            remesh = np.concatenate(values)
            points = remesh[:, 0]
            self.velocity = remesh[:, 1]
            self.dr = remesh[:, 2:].real
        self.curves = [Boundary(z) for z in np.split(points, 2)]
        self.M = np.block(
            [
                [matrix_block(c.points, d, self.k, c is d) for d in self.curves]
                for c in self.curves
            ]
        )
        self.lu = linalg.lu_factor(self.M, check_finite=False)
        self.inc = np.exp(1j * self.k * (points * np.exp(-1j * self.alpha)).real)
        self.mu = linalg.lu_solve(self.lu, -self.inc, check_finite=False)
        blocks = []
        for c in self.curves:
            if self.quad == 1:
                blocks.append(matrix_block(self.sample, c, self.k))
                continue
            fine = Boundary(signal.resample(c.points, self.n * self.quad))
            maps = []
            nyquist = (-1.0) ** np.arange(self.n)
            for ix in range(0, self.nobs, 64):
                M = matrix_block(
                    self.sample[ix : min(ix + 64, self.nobs)], fine, self.k
                )
                A = self.quad * signal.resample(M, self.n, axis=1)
                A -= 0.5 * (A @ nyquist / self.n)[:, None] * nyquist
                maps.append(A)
            blocks.append(
                np.vstack([*maps, matrix_block(self.sample[self.nobs :], c, self.k)])
            )
        self.obs = np.column_stack(blocks)
        u = (
            np.exp(1j * self.k * (self.sample * np.exp(-1j * self.alpha)).real)
            + self.obs @ self.mu
        )
        self.wall, self.bulk = np.split(u, 2)
        self.amp = np.linalg.norm(self.bulk) / self.nobs**0.5
        self.e = np.mean(abs(self.bulk) ** 2)
        self.p = np.mean(self.bulk**2)
        self.rank = ((self.e - abs(self.p)) / (self.e + abs(self.p))) ** 0.5

    def scan(self, x, n):
        self.update(x)
        pos = np.concatenate([c.points for c in self.curves])
        aa = grid(n, 0.137)
        incdir = np.exp(-1j * aa)
        inc = np.exp(1j * self.k * (pos[:, None] * incdir).real)
        mu = linalg.lu_solve(self.lu, -inc, check_finite=False)
        u = np.exp(1j * self.k * (self.sample[:, None] * incdir).real) + self.obs @ mu
        w, g = np.split(u, 2)
        a = np.mean(abs(g) ** 2, axis=0) ** 0.5
        p = abs(np.mean(g * g, axis=0))
        r = np.sqrt((a * a - p) / (a * a + p))
        rms = np.mean(abs(w) ** 2, axis=0) ** 0.5
        feasible = (a > self.guards[0]) & (r > self.guards[1])
        merit = (
            rms
            + 2 * np.maximum(self.guards[0] - a, 0)
            + 2 * np.maximum(self.guards[1] - r, 0)
        )
        if not np.any(feasible):
            j = np.argmin(merit)
        else:
            j = np.argmin(np.where(feasible, rms, np.inf))
        self.alpha = aa[j]
        self.last = None
        return dict(
            angle=float(aa[j]),
            rms=float(rms[j]),
            amp=float(a[j]),
            rank=float(r[j]),
            maxamp=float(max(a)),
        )

    def values(self, x):
        self.update(x)
        return np.r_[
            self.wall.real / self.nobs**0.5,
            self.wall.imag / self.nobs**0.5,
            8 * min(self.amp - self.guards[0], 0),
            8 * min(self.rank - self.guards[1], 0),
        ]

    def derivative(self, x):
        self.update(x)
        if self.J is not None:
            return self.J
        S = np.block(
            [
                [single_block(c, d, self.k, c is d) for d in self.curves]
                for c in self.curves
            ]
        )
        weights = np.concatenate([c.weight for c in self.curves])
        normal = np.concatenate([c.normal for c in self.curves])
        K = self.M + 1j * self.k * S
        K[np.diag_indices(len(weights))] -= 0.5
        dual = K.T @ (weights * self.mu) / weights
        second = tangential(
            S @ tangential(self.mu, self.curves), self.curves
        ) + self.k**2 * (
            normal.real * (S @ (normal.real * self.mu))
            + normal.imag * (S @ (normal.imag * self.mu))
        )
        q = (
            1j * self.k * (normal * np.exp(-1j * self.alpha)).real * self.inc
            + second
            - 1j * self.k * (dual - 0.5 * self.mu)
        )
        data = -(q * (normal.conj() * self.velocity).real)[:, None] * self.dr
        dmu = linalg.lu_solve(self.lu, data, check_finite=False)
        w, b = np.split(self.obs @ dmu, 2)
        de = 2 * np.real(np.mean(self.bulk.conj()[:, None] * b, axis=0))
        dp = 2 * np.real(
            (self.p.conj() / max(abs(self.p), 1e-25))
            * np.mean(self.bulk[:, None] * b, axis=0)
        )
        da = de / (2 * self.amp)
        dr = ((de - dp) - self.rank**2 * (de + dp)) / (
            2 * self.rank * (self.e + abs(self.p))
        )
        self.J = np.vstack(
            (
                w.real / self.nobs**0.5,
                w.imag / self.nobs**0.5,
                8 * (self.amp < self.guards[0]) * da,
                8 * (self.rank < self.guards[1]) * dr,
            )
        )
        return self.J

    def oversampled(self, x, factor):
        self.update(x)
        potential = np.exp(1j * self.k * (self.sample * np.exp(-1j * self.alpha)).real)
        for curve, mu in zip(self.curves, np.split(self.mu, 2)):
            n = factor * len(mu)
            fine = Boundary(signal.resample(curve.points, n))
            fine_mu = signal.resample(mu, n)
            for ix in range(0, len(potential), 80):
                sl = slice(ix, ix + 80)
                potential[sl] += matrix_block(self.sample[sl], fine, self.k) @ fine_mu
        w, b = np.split(potential, 2)
        e = np.mean(abs(b) ** 2)
        p = abs(np.mean(b**2))
        return dict(
            rms=float(np.mean(abs(w) ** 2) ** 0.5),
            peak=float(max(abs(w))),
            guard=float(e**0.5),
            ratio=float(((e - p) / (e + p)) ** 0.5),
        )

    def metrics(self, x):
        self.update(x)
        return dict(
            rms=float(np.mean(abs(self.wall) ** 2) ** 0.5),
            peak=float(max(abs(self.wall))),
            guard=float(self.amp),
            ratio=float(self.rank),
            min_move=float(min(self.displacement)),
            max_move=float(max(self.displacement)),
        )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n", type=int, default=480)
    ap.add_argument("--degree", type=int, default=6)
    ap.add_argument("--alpha", type=float, default=0)
    ap.add_argument("--near", action="store_true")
    ap.add_argument("--nose", type=float, default=0.0)
    ap.add_argument("--wide", action="store_true")
    ap.add_argument("--retwist", action="store_true")
    ap.add_argument("--balanced", action="store_true")
    ap.add_argument("--quad", type=int, default=1)
    ap.add_argument("--tips", type=float, default=0.004)
    ap.add_argument("--upsample", type=int, default=4)
    ap.add_argument("--mean", type=float, default=0.0)
    ap.add_argument("--scan-mean", nargs="*", type=float)
    ap.add_argument("--moving-scan", type=int, default=0)
    ap.add_argument("--k", type=float)
    ap.add_argument("--guard", nargs=2, type=float, default=[2.0, 0.23])
    ap.add_argument("--steps", type=int, default=35)
    ap.add_argument("--offset", type=float, default=0.219)
    ap.add_argument("--angle-count", type=int, default=0)
    ap.add_argument("--resume")
    ap.add_argument("--output")
    ap.add_argument("--verify", nargs="*", type=int)
    ap.add_argument("--test-jac", action="store_true")
    ap.add_argument("--fd-prefix", type=int)
    args = ap.parse_args()
    k = args.k or dipole_frequency(10)
    alpha = args.alpha
    if args.angle_count:
        from counterexample_offset_open_rings import response

        result = response(
            k,
            args.n,
            grid(args.angle_count, 0.137),
            protected_layout(1.8, 21, 0.21),
            24,
            0,
        )
        print("angle scan", result, flush=True)
        alpha = result["angle"]
    x = np.zeros(2 * args.degree + 1)
    x[0] = args.mean
    if args.resume:
        record = json.loads(Path(args.resume).read_text())
        v = record["x"]
        d = (len(v) - 1) // 2
        x[: min(d, args.degree) + 1] = v[: min(d, args.degree) + 1]
        x[args.degree + 1 : args.degree + 1 + min(d, args.degree)] = v[
            d + 1 : d + 1 + min(d, args.degree)
        ]
        alpha = record["alpha"]
        args.near = record.get("near", args.near)
        args.nose = record.get("nose", args.nose)
        args.wide = record.get("wide", args.wide)
        args.retwist = record.get("retwist", args.retwist)
        args.balanced = args.balanced or record.get("balanced", False)
        args.tips = record.get("tips", args.tips)
    if args.verify:
        for i, n in enumerate(args.verify):
            fit = ShapeFit(
                n,
                args.degree,
                k,
                alpha,
                args.guard,
                997,
                0.397 + 0.191 * i,
                near=args.near,
                nose=args.nose,
                wide=args.wide,
                retwist=args.retwist,
                balanced=args.balanced,
                tips=args.tips,
            )
            print(
                "verify",
                n,
                fit.metrics(x),
                fit.oversampled(x, args.upsample),
                flush=True,
            )
        return
    fit = ShapeFit(
        args.n,
        args.degree,
        k,
        alpha,
        args.guard,
        offset=args.offset,
        near=args.near,
        nose=args.nose,
        wide=args.wide,
        retwist=args.retwist,
        balanced=args.balanced,
        quad=args.quad,
        tips=args.tips,
    )
    if args.scan_mean:
        best = np.inf
        xx = x.copy()
        for mean in args.scan_mean:
            xx[0] = mean
            r = fit.scan(xx, args.moving_scan or 72)
            v = (
                r["rms"]
                + 2 * max(args.guard[0] - r["amp"], 0)
                + 2 * max(args.guard[1] - r["rank"], 0)
            )
            print("seed scan", mean, r, flush=True)
            if v < best:
                best = v
                x = xx.copy()
                alpha = r["angle"]
        fit.alpha = alpha
        fit.last = None
    elif args.moving_scan:
        r = fit.scan(x, args.moving_scan)
        alpha = r["angle"]
        print("shaped scan", r, flush=True)
    print("start", k, alpha, fit.metrics(x), flush=True)
    if args.test_jac:
        jac = fit.derivative(x)
        vec = np.random.default_rng(329).normal(size=len(x))
        vec /= np.linalg.norm(vec)
        h = 2e-6
        fd = (fit.values(x + h * vec) - fit.values(x - h * vec)) / (2 * h)
        print(
            "shape derivative relative check",
            np.linalg.norm(fd - jac @ vec) / np.linalg.norm(fd),
            flush=True,
        )
    count = [0]
    best = [np.inf]

    def f(xx):
        val = fit.values(xx)
        cost = np.linalg.norm(val)
        count[0] += 1
        if cost < best[0]:
            best[0] = cost
            met = fit.metrics(xx)
            if count[0] in (1, 2, 4, 8) or count[0] % 8 == 0:
                print("improving", count[0], met, flush=True)
            if args.output:
                Path(args.output).write_text(
                    json.dumps(
                        dict(
                            k=k,
                            alpha=alpha,
                            n=args.n,
                            degree=args.degree,
                            near=args.near,
                            nose=args.nose,
                            wide=args.wide,
                            retwist=args.retwist,
                            balanced=args.balanced,
                            quad=args.quad,
                            tips=args.tips,
                            x=xx.tolist(),
                            metrics=met,
                        ),
                        indent=2,
                    )
                    + "\n"
                )
        return val

    var = np.arange(len(x))
    if args.fd_prefix is not None:
        low = min(args.fd_prefix, args.degree)
        var = np.r_[np.arange(low + 1), args.degree + 1 + np.arange(low)]

    def expand(xx):
        v = x.copy()
        v[var] = xx
        return v

    ans = optimize.least_squares(
        lambda xx: f(expand(xx)),
        x[var],
        jac=fit.derivative if args.fd_prefix is None else "2-point",
        diff_step=3e-5,
        max_nfev=args.steps,
        bounds=(-2.5, 2.5) if args.near else (-0.45, 0.45),
        ftol=1e-11,
        xtol=1e-10,
        gtol=1e-10,
    )
    print("final", ans.message, fit.metrics(expand(ans.x)), flush=True)


if __name__ == "__main__":
    main()
