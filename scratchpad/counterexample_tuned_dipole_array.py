"""Tune the dipole eigenspace of a fixed chiral oval, then fit an external array."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.optimize import least_squares, minimize, root
from scipy.special import hankel1, h1vp, gammaln, jv, jvp
from counterexample_asymmetric_ring import BASE, CENTERS, K
from counterexample_all_radius_wall_search import grid, guard_values
from counterexample_ring_doublet import FIRST_DIPOLE as J11

RING_COUNT = len(CENTERS)
EPSILON = 0.009
PHASE = np.pi / 7


def small_bessel_scales(m):
    order = abs(m)
    return np.exp(order * np.log(J11 / 2) - gammaln(order + 1))


def oval(theta, controls):
    mean, cosine, sine = controls
    h = 1 + mean + cosine * np.cos(2 * theta) + sine * np.sin(2 * theta)
    hp = -2 * cosine * np.sin(2 * theta) + 2 * sine * np.cos(2 * theta)
    h += EPSILON * (np.cos(3 * theta) + 0.61 * np.cos(4 * theta + PHASE))
    hp -= EPSILON * (3 * np.sin(3 * theta) + 2.44 * np.sin(4 * theta + PHASE))
    return (J11 / K) * np.exp(1j * theta) * (h + 1j * hp)


class TunedBasis:
    def __init__(self, order):
        self.order = order
        self.m = np.arange(-order, order + 1)
        self.sel = np.flatnonzero(abs(self.m) == 1)
        self.other = np.flatnonzero(abs(self.m) != 1)
        self.scales = small_bessel_scales(self.m)
        self.theta = grid(6 * (2 * order + 1), 0.0)

        def folded(controls):
            coeff, remainder = self.fold(controls)
            return [remainder[0, 0].real, remainder[1, 0].real, remainder[1, 0].imag]

        sol = root(folded, [0, 0, 0], tol=2e-12)
        self.controls = sol.x
        self.coeff, self.remainder = self.fold(self.controls)

    def dictionary(self, z):
        return (jv(abs(self.m), K * abs(z[:, None])) / self.scales) * np.exp(
            1j * self.m * np.angle(z[:, None])
        )

    def fold(self, controls):
        mat = np.fft.fft(self.dictionary(oval(self.theta, controls)), axis=0)[
            self.m
        ] / len(self.theta)
        full = np.zeros((len(self.m), 2), complex)
        full[self.sel] = np.eye(2)
        other = self.other
        full[other] = np.linalg.solve(
            mat[np.ix_(other, other)], -mat[np.ix_(other, self.sel)]
        )
        return full, mat[self.sel] @ full

    def report(self):
        theta = grid(1201, 0.37)
        wall = oval(theta, self.controls)
        print(
            "basis order/controls/scalar skew remainder/independent pointwise basis trace",
            self.order,
            self.controls,
            abs(self.remainder[0, 0].imag),
            np.max(abs(self.dictionary(wall) @ self.coeff)),
            flush=True,
        )


def hankel_table(indices, delta):
    return hankel1(indices, K * abs(delta)) * np.exp(1j * np.angle(delta) * indices)


class MovingArray:
    """Native Fourier multipoles with analytic derivatives for radii, centers and incidence."""

    def __init__(self, order, central, satellites=0):
        self.count = 7 + satellites
        self.ref_centers = np.r_[
            CENTERS,
            1.62
            * np.exp(1j * (grid(satellites, 0.43) if satellites else np.array([]))),
        ]
        self.ref_radii = np.r_[np.full(7, BASE), np.full(satellites, 0.13)]
        self.m = np.arange(-order, order + 1)
        self.q = np.arange(-central, central + 1)
        self.ref = hankel1(self.m, K * self.ref_radii[:, None])
        self.diff = self.m[None, :] - self.m[:, None]
        self.cdiff = self.m[None, :] - self.q[:, None]
        self.orders = np.arange(-2 * order - 1, 2 * order + 2)
        self.corders = np.arange(-order - central - 1, order + central + 2)
        self.scale = small_bessel_scales(self.q) * np.where(
            self.q < 0, (-1.0) ** abs(self.q), 1.0
        )
        self.n = len(self.m)
        self.last = None

    def translated(self, delta, src, center=False):
        orders = self.corders if center else self.orders
        indices = (self.cdiff if center else self.diff) - orders[0]
        table = hankel_table(orders, delta)
        value = table[indices] / self.ref[src]
        minus = table[indices - 1] / self.ref[src]
        plus = table[indices + 1] / self.ref[src]
        return value, K / 2 * (minus - plus), 0.5j * K * (minus + plus)

    def solve(self, x):
        if self.last is not None and np.array_equal(self.last, x):
            return
        self.last = x.copy()
        m, n = self.m, self.n
        count = self.count
        nv = 3 * count + 1
        self.radii = a = self.ref_radii * (1 + x[:count])
        self.centers = z = (
            self.ref_centers + x[count : 2 * count] + 1j * x[2 * count : 3 * count]
        )
        alpha = x[-1]
        self.alpha = alpha
        rr = jv(m, K * a[:, None])
        hh = hankel1(m, K * a[:, None]) / self.ref
        plane = np.exp(1j * K * np.real(z * np.exp(-1j * alpha)))
        inc = plane[:, None] * (1j**m) * np.exp(-1j * m * alpha)
        shape = (count, n, count, n)
        ts = np.zeros(shape, complex)
        tx = np.zeros(shape, complex)
        ty = np.zeros(shape, complex)
        out = np.empty((len(self.q), count, n), complex)
        ox = np.empty_like(out)
        oy = np.empty_like(out)
        for i in range(count):
            out[:, i], ox[:, i], oy[:, i] = self.translated(-z[i], i, True)
            for j in range(count):
                if i != j:
                    ts[i, :, j], tx[i, :, j], ty[i, :, j] = self.translated(
                        z[i] - z[j], j
                    )
        system = (rr[:, :, None, None] * ts).reshape(count * n, count * n)
        system[np.diag_indices(count * n)] += hh.ravel()
        lu = lu_factor(system)
        local = lu_solve(lu, -(inc * rr).ravel()).reshape(count, n)
        self.local = local
        reg = inc + np.einsum("imjn,jn->im", ts, local)
        deriv = np.zeros((count, n, nv), complex)
        da = (
            -K
            * self.ref_radii[:, None]
            * (
                jvp(m, K * a[:, None]) * reg
                + h1vp(m, K * a[:, None]) * local / self.ref
            )
        )
        for i in range(count):
            deriv[i, :, i] = da[i]
        for offset, dt, incident_direction in [
            (count, tx, np.cos(alpha)),
            (2 * count, ty, np.sin(alpha)),
        ]:
            prod = np.einsum("imjn,jn->imj", dt, local)
            deriv[:, :, offset : offset + count] = rr[:, :, None] * prod
            for i in range(count):
                deriv[i, :, offset + i] -= rr[i] * (
                    prod[i].sum(axis=1) + 1j * K * incident_direction * inc[i]
                )
        deriv[:, :, -1] = (
            -1j * rr * inc * (K * np.imag(z * np.exp(-1j * alpha))[:, None] - m)
        )
        dl = lu_solve(lu, deriv.reshape(count * n, nv))
        center_inc = (1j**self.q) * np.exp(-1j * self.q * alpha)
        self.native = center_inc + out.reshape(len(self.q), -1) @ local.ravel()
        dc = out.reshape(len(self.q), -1) @ dl
        for i in range(count):
            dc[:, count + i] -= ox[:, i] @ local[i]
            dc[:, 2 * count + i] -= oy[:, i] @ local[i]
        dc[:, -1] -= 1j * self.q * center_inc
        self.coeff = self.scale * self.native
        self.jac = self.scale[:, None] * dc

    def direct(self, z):
        v = np.exp(1j * K * np.real(z * np.exp(-1j * self.alpha)))
        for c, weights, ref in zip(self.centers, self.local, self.ref):
            dz = z - c
            v += (
                hankel1(self.m, K * abs(dz[:, None]))
                * np.exp(1j * self.m * np.angle(dz[:, None]))
            ) @ (weights / ref)
        return v


class Match:
    def __init__(self, order, central, satellites=0):
        self.basis = TunedBasis(central)
        self.arr = MovingArray(order, central, satellites)
        self.theta = grid(96, 0.27)
        self.guard = self.basis.dictionary((1.84 / K) * np.exp(1j * self.theta))
        self.wall = self.basis.dictionary(oval(self.theta, self.basis.controls))
        self.last = None

    def data(self, x):
        if self.last is not None and np.array_equal(self.last, x):
            return
        self.last = x.copy()
        a, b = self.arr, self.basis
        a.solve(x)
        self.defect = a.coeff - b.coeff @ a.coeff[b.sel]
        self.defect_d = a.jac - b.coeff @ a.jac[b.sel]
        self.trace = self.wall @ a.coeff
        self.trace_d = self.wall @ a.jac
        g = self.guard @ a.coeff
        dg = self.guard @ a.jac
        energy = np.mean(abs(g) ** 2)
        sq = np.mean(g**2)
        split = abs(sq)
        self.amp, self.rank = guard_values(g)
        de = 2 * np.real(np.mean(np.conj(g[:, None]) * dg, axis=0))
        ds = 2 * np.real(
            (np.conj(sq) / max(split, 1e-18)) * np.mean(g[:, None] * dg, axis=0)
        )
        d_amp = de / (2 * self.amp)
        d_rank = ((de - ds) - self.rank**2 * (de + ds)) / (
            2 * self.rank * (energy + split)
        )
        con = [self.amp - 3.015, self.rank - 0.353]
        jac = [d_amp, d_rank]
        for i in range(7):
            j = (i + 1) % 7
            d = a.centers[i] - a.centers[j]
            con.append(abs(d) - a.radii[i] - a.radii[j] - 0.035)
            n = a.count
            row = np.zeros(3 * n + 1)
            row[i] = -a.ref_radii[i]
            row[j] = -a.ref_radii[j]
            row[n + i] = d.real / abs(d)
            row[n + j] = -row[n + i]
            row[2 * n + i] = d.imag / abs(d)
            row[2 * n + j] = -row[2 * n + i]
            jac.append(row)
        self.con = np.array(con)
        self.con_d = np.array(jac)

    def diagnostics(self, x):
        self.data(x)
        return dict(
            rms=float(np.mean(abs(self.trace) ** 2) ** 0.5),
            peak=float(max(abs(self.trace))),
            amp=float(self.amp),
            rank=float(self.rank),
            clearance=float(min(self.con[2:]) + 0.035),
            order_rms=[
                float(np.linalg.norm(self.defect[abs(self.basis.m) == m]))
                for m in range(9)
            ],
        )

    def optimize(self, x, kind, degree, niter):
        idx = (abs(self.basis.m) <= degree) & (abs(self.basis.m) != 1)

        def pair(x):
            self.data(x)
            if kind == "wall":
                return self.trace / np.sqrt(len(self.theta)), self.trace_d / np.sqrt(
                    len(self.theta)
                )
            return self.defect[idx], self.defect_d[idx]

        def objective(x):
            res, j = pair(x)
            return 0.5 * np.vdot(res, res).real, np.real(res.conj() @ j)

        def cons(x):
            self.data(x)
            return self.con

        def jac_cons(x):
            self.data(x)
            return self.con_d

        low = np.r_[np.full(7, -0.22), np.full(14, -0.14), x[-1] - 1.3]
        high = np.r_[np.full(7, 0.22), np.full(14, 0.14), x[-1] + 1.3]
        weights = np.r_[8.0, 20.0, np.full(7, 8.0)]

        def residual(x):
            r, _ = pair(x)
            return np.r_[r.real, r.imag, weights * np.minimum(0, self.con)]

        def derivative(x):
            _, dr = pair(x)
            return np.vstack(
                (dr.real, dr.imag, (weights * (self.con < 0))[:, None] * self.con_d)
            )

        first = least_squares(
            residual,
            x,
            jac=derivative,
            bounds=(low, high),
            x_scale="jac",
            max_nfev=niter,
            ftol=1e-12,
            xtol=1e-12,
            gtol=1e-12,
        )
        x = first.x
        old_val = objective(x)[0]
        trust = np.r_[np.full(21, 0.035), 0.22]
        for attempt in range(4):
            local_low, local_high = (
                np.maximum(low, x - trust),
                np.minimum(high, x + trust),
            )
            opt = minimize(
                objective,
                x,
                jac=True,
                method="SLSQP",
                bounds=np.c_[local_low, local_high],
                constraints=(dict(type="ineq", fun=cons, jac=jac_cons),),
                options=dict(maxiter=min(130, niter), ftol=3e-14),
            )
            if min(cons(opt.x)) >= -1e-7 and (
                opt.fun <= max(old_val * 1.025, 1e-21) or min(cons(x)) < -1e-7
            ):
                x, old_val = opt.x, opt.fun
            else:
                trust *= 0.25
        return (
            x,
            f"least-squares {first.nfev}; last local constrained solve: {opt.message}",
        )


def follow_jet(match, x, degree, steps=100):
    """Newton correction with the two guard singular values fixed."""
    match.data(x)
    count = match.arr.count
    amp = max(3.025, match.amp)
    ratio = max(0.36, match.rank)
    index = (abs(match.basis.m) <= degree) & (abs(match.basis.m) != 1)

    def residual(x):
        match.data(x)
        v = match.defect[index]
        return np.r_[
            v.real, v.imag, (match.amp - amp) * 0.6, (match.rank - ratio) * 1.5
        ]

    def derivative(x):
        match.data(x)
        j = match.defect_d[index]
        return np.vstack((j.real, j.imag, 0.6 * match.con_d[0], 1.5 * match.con_d[1]))

    for j in range(steps):
        v = residual(x)
        if np.linalg.norm(v) < 8e-13:
            break
        d = derivative(x)
        dx = np.linalg.lstsq(d, -v, rcond=1e-11)[0]
        # Preserve separated disks and material clearance throughout.
        step = min(1, 0.06 / max(abs(dx)))
        ok = False
        for _ in range(22):
            candidate = x + step * dx
            r = residual(candidate)
            if (
                min(candidate[:count]) > -0.82
                and max(candidate[:count]) < 1.40
                and np.max(abs(candidate[count : 3 * count])) < 0.65
                and min(abs(match.arr.centers) - match.arr.radii) > 0.47
                and all(
                    abs(match.arr.centers[i] - match.arr.centers[other])
                    - match.arr.radii[i]
                    - match.arr.radii[other]
                    > 0.02
                    for i in range(count)
                    for other in range(i)
                )
                and min(match.con[2:]) > -0.012
                and np.linalg.norm(r) < np.linalg.norm(v) * (1 - 0.15 * step)
            ):
                x = candidate
                ok = True
                break
            step *= 0.5
        if not ok:
            break
    return (
        x,
        f"Newton {j + 1}, residual {np.linalg.norm(residual(x)):.5e}, min singular {np.linalg.svd(derivative(x), compute_uv=False)[-1]:.5e}",
    )


def validate(x, degree, order=26, central=44):
    satellites = (len(x) - 1) // 3 - 7
    match = Match(order, central, satellites)
    match.data(x)
    a, b = match.arr, match.basis
    theta = grid(1001, 0.415)
    wall = oval(theta, b.controls)
    r = np.abs(wall)[:, None]
    phase = np.angle(wall)[:, None]
    d = theta[:, None] - phase
    exp = np.exp(1j * b.m * phase)
    normal = (
        exp
        / b.scales
        * (
            K * np.cos(d) * jvp(abs(b.m), K * r)
            + np.sin(d) / r * (1j * b.m) * jv(abs(b.m), K * r)
        )
    )
    c = a.coeff
    ca = b.coeff @ c[b.sel]
    native = a.direct(wall)
    mw = b.dictionary(wall)
    wall_normal = normal @ c
    fitted_normal = normal @ ca
    interior_disk_wall = np.ravel(
        a.centers[:, None] + a.radii[:, None] * np.exp(1j * grid(127, 0.23))
    )
    ix = (abs(b.m) <= degree) & (abs(b.m) != 1)
    dv = a.jac[ix] - b.coeff[ix] @ a.jac[b.sel]
    least_sv = np.linalg.svd(
        np.vstack((dv.real, dv.imag, 0.6 * match.con_d[0], 1.5 * match.con_d[1])),
        compute_uv=False,
    )[-1]
    gap = min(
        abs(a.centers[j] - a.centers[i]) - a.radii[i] - a.radii[j]
        for i in range(a.count)
        for j in range(i)
    )
    cb = b.dictionary(wall) @ b.coeff
    cn = normal @ b.coeff
    proj = np.linalg.lstsq(cn, wall_normal, rcond=None)[0]
    return dict(
        order=order,
        central=central,
        controls=b.controls.tolist(),
        basis_peak=float(np.max(abs(cb))),
        jet_norm=float(np.linalg.norm(match.defect[ix])),
        jet_min_sv=float(least_sv),
        next_mode_norm=float(np.linalg.norm(match.defect[abs(b.m) == degree + 1])),
        trace_rms=float(np.mean(abs(native) ** 2) ** 0.5),
        trace_peak=float(max(abs(native))),
        guard_rms=float(match.amp),
        guard_ratio=float(match.rank),
        minimum_gap=float(gap),
        normal_defect_by_fixed_jet_fit=float(
            np.linalg.norm(wall_normal - fitted_normal) / np.linalg.norm(wall_normal)
        ),
        best_normal_projection_error=float(
            np.linalg.norm(wall_normal - cn @ proj) / np.linalg.norm(wall_normal)
        ),
        native_boundary_max=float(max(abs(a.direct(interior_disk_wall)))),
        native_independent_evaluation=float(max(abs(native - mw @ c))),
    )


def seeds(number):
    source = Path(__file__).with_name("counterexample_seven_radius_candidates.json")
    xs = [np.array(row["x"])[:8] for row in json.loads(source.read_text())["results"]]
    rng = np.random.default_rng(2198)
    for i in range(number):
        pre = xs[i % 2].copy()
        c = np.zeros(14)
        if i >= 2:
            pre[:7] += rng.normal(0, 0.026, 7)
            pre[-1] += rng.uniform(-0.25, 0.25)
            c = rng.uniform(-0.03, 0.03, 14)
        yield np.r_[pre[:7], c, pre[7]]


def run(args):
    match = Match(args.order, args.central, args.satellites)
    match.basis.report()
    outcomes = []
    initial = list(seeds(args.starts))
    if args.resume:
        saved = json.loads(Path(args.resume).read_text())
        initial = [np.array(row["x"]) for row in saved["results"][: args.starts]]
    if args.satellites:
        if args.kind != "newton":
            raise ValueError("satellite search uses minimum-norm Newton correction")
        count = 7 + args.satellites
        expanded = []
        for xx in initial:
            if len(xx) == 3 * count + 1:
                expanded.append(xx)
            elif len(xx) == 22:
                expanded.append(
                    np.r_[
                        xx[:7],
                        np.zeros(args.satellites),
                        xx[7:14],
                        np.zeros(args.satellites),
                        xx[14:21],
                        np.zeros(args.satellites),
                        xx[-1],
                    ]
                )
            else:
                raise ValueError("unexpected saved array size")
        initial = expanded
    for i, x in enumerate(initial):
        x, stat = (
            follow_jet(match, x, args.degree, args.iter)
            if args.kind == "newton"
            else match.optimize(x, args.kind, args.degree, args.iter)
        )
        metrics = match.diagnostics(x)
        print(i, stat, metrics, flush=True)
        outcomes.append(dict(x=x.tolist(), stats=metrics, status=stat))
        if args.output:
            Path(args.output).write_text(
                json.dumps(
                    dict(kind=args.kind, degree=args.degree, results=outcomes), indent=2
                )
                + "\n"
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--order", type=int, default=11)
    p.add_argument("--central", type=int, default=22)
    p.add_argument("--degree", type=int, default=5)
    p.add_argument("--kind", choices=("wall", "jet", "newton"), default="wall")
    p.add_argument("--satellites", type=int, default=0)
    p.add_argument("--starts", type=int, default=7)
    p.add_argument("--iter", type=int, default=220)
    p.add_argument("--resume")
    p.add_argument("--output")
    p.add_argument("--verify")
    args = p.parse_args()
    if args.verify:
        data = json.loads(Path(args.verify).read_text())
        for row in data["results"]:
            print(
                validate(
                    np.array(row["x"]),
                    row.get("degree", data.get("degree", 3)),
                    args.order,
                    args.central,
                ),
                flush=True,
            )
    else:
        run(args)
