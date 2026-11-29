"""Fit all seven disk radii, the traveling incidence, and a real Fourier wall simultaneously.

Run with OPENBLAS_NUM_THREADS=1 and SciPy. The disk centers, reference radius, and
wavenumber come from counterexample_asymmetric_ring. Reported traces use the
unmodified native obstacle only.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import lu_factor, lu_solve, lstsq
from scipy.optimize import least_squares, minimize, LinearConstraint
from scipy.special import jv, jvp, hankel1, h1vp
from counterexample_asymmetric_ring import AsymmetricArray, CENTERS, COUNT, BASE, K
from counterexample_ring_doublet import FIRST_DIPOLE, best_radial_trace, vortices


def wall_basis(theta, degree):
    multiples = theta[:, None] * np.arange(1, degree + 1)
    return np.column_stack((np.ones(len(theta)), np.cos(multiples), np.sin(multiples)))


def grid(count, offset):
    return 2 * np.pi * (np.arange(count) + offset) / count


class NativeRing(AsymmetricArray):
    def factor(self, defects):
        self.radii = BASE * (1 + defects)
        ka = K * self.radii[:, None]
        self.regular = jv(self.m, ka)
        radiation = hankel1(self.m, ka) / self.ref
        self.system = lu_factor(
            self.regular.ravel()[:, None] * self.interaction
            + np.diag(radiation.ravel())
        )

    def field(self, angles):
        angular = (1j ** self.m[:, None]) * np.exp(-1j * self.m[:, None] * angles)
        phase = np.exp(1j * K * np.real(CENTERS[:, None] * np.exp(-1j * angles)))
        self.incident = (phase[:, None, :] * angular).reshape(-1, len(angles))
        self.local = lu_solve(
            self.system, -self.regular.ravel()[:, None] * self.incident
        )
        self.incident_center = (1j ** self.q[:, None]) * np.exp(
            -1j * self.q[:, None] * angles
        )
        self.coef = self.incident_center + self.translation @ self.local
        self.angles = angles
        return self.coef

    def field_jacobian(self, alpha):
        ka = K * self.radii[:, None]
        rhs = np.zeros((self.local.size, COUNT + 1), complex)
        local = self.local[:, 0].reshape(COUNT, -1)
        regular = (self.incident[:, 0] + self.interaction @ self.local[:, 0]).reshape(
            COUNT, -1
        )
        dr = (
            -K
            * BASE
            * (jvp(self.m, ka) * regular + h1vp(self.m, ka) / self.ref * local)
        )
        for j in range(COUNT):
            rhs[j * len(self.m) : (j + 1) * len(self.m), j] = dr[j]
        angular = K * np.imag(CENTERS * np.exp(-1j * alpha))[:, None] - self.m
        rhs[:, -1] = -1j * (angular * self.regular).ravel() * self.incident[:, 0]
        deriv = self.translation @ lu_solve(self.system, rhs)
        deriv[:, -1] += -1j * self.q * self.incident_center[:, 0]
        return deriv


def guard_values(values):
    e = np.mean(abs(values) ** 2, axis=0)
    z = np.mean(values**2, axis=0)
    s = abs(z)
    return np.sqrt(e), np.sqrt(np.maximum(e - s, 0) / (e + s))


class Fit:
    def __init__(self, order, central, angles, degree):
        self.ring = NativeRing(order, central)
        self.theta = grid(angles, 0.29)
        self.basis = wall_basis(self.theta, degree)
        self.angular = np.exp(1j * self.theta[:, None] * self.ring.q)
        self.guard = self.angular * jv(self.ring.q, 1.84)
        self.last = None

    def evaluate(self, x):
        if self.last is not None and np.array_equal(x, self.last):
            return
        self.last = x.copy()
        ring = self.ring
        ring.factor(x[:COUNT])
        coef = ring.field(x[COUNT : COUNT + 1])[:, 0]
        dc = ring.field_jacobian(x[COUNT])
        radial = FIRST_DIPOLE + self.basis @ x[COUNT + 1 :]
        bessel = jv(ring.q, radial[:, None])
        basis = self.angular * bessel
        field = basis @ coef
        # J_n'(x) = n J_n(x)/x - J_(n+1)(x), including negative orders.
        next_bessel = np.column_stack((bessel[:, 1:], jv(ring.q[-1] + 1, radial)))
        radial_deriv = (
            self.angular * (ring.q * bessel / radial[:, None] - next_bessel)
        ) @ coef
        derivative = np.column_stack((basis @ dc, radial_deriv[:, None] * self.basis))
        guard = self.guard @ coef
        dg = self.guard @ dc
        energy = np.mean(abs(guard) ** 2)
        squared = np.mean(guard**2)
        split = abs(squared)
        de = 2 * np.real(np.mean(guard.conj()[:, None] * dg, axis=0))
        ds = 2 * np.real(
            np.conj(squared) / max(split, 1e-20) * np.mean(guard[:, None] * dg, axis=0)
        )
        amp = np.sqrt(energy)
        ratio = np.sqrt(max(energy - split, 1e-20) / (energy + split))
        d_amp = de / (2 * amp)
        d_ratio = ((de - ds) - ratio**2 * (de + ds)) / (2 * ratio * (energy + split))
        n = len(radial)
        # Small safety margins ensure independently tested candidates remain admissible.
        constraints = np.array([3.02 - amp, 0.353 - ratio])
        weights = np.array([15.0, 35.0])
        pen = np.maximum(constraints, 0) * weights
        dpen = np.zeros((2, len(x)))
        dpen[:, : COUNT + 1] = (
            np.array([-d_amp, -d_ratio]) * ((constraints > 0) * weights)[:, None]
        )
        # Bound the entire sampled graph inside the disk-free dipole band.
        lo, hi = 0.84 * FIRST_DIPOLE, 1.16 * FIRST_DIPOLE
        wall_pen = 10 * (np.minimum(radial - lo, 0) + np.maximum(radial - hi, 0))
        wall_dp = np.zeros((n, len(x)))
        wall_dp[:, COUNT + 1 :] = (
            10 * ((radial < lo) | (radial > hi))[:, None] * self.basis
        )
        self.complex_values = field
        self.complex_jacobian = derivative
        self.res = np.r_[
            field.real / np.sqrt(n), field.imag / np.sqrt(n), pen, wall_pen / np.sqrt(n)
        ]
        self.der = np.vstack(
            (
                derivative.real / np.sqrt(n),
                derivative.imag / np.sqrt(n),
                dpen,
                wall_dp / np.sqrt(n),
            )
        )
        self.guard_der = np.zeros((2, len(x)))
        self.guard_der[:, : COUNT + 1] = np.array([d_amp, d_ratio])
        self.metrics = (
            float(np.mean(abs(field) ** 2) ** 0.5),
            float(max(abs(field))),
            float(amp),
            float(ratio),
        )

    def values(self, x):
        self.evaluate(x)
        return self.res

    def jacobian(self, x):
        self.evaluate(x)
        return self.der


def initialization(fit, count, seed, n_start):
    rng = np.random.default_rng(seed)
    ring = fit.ring
    # Shortlist by the absolute trace on the unperturbed node circle, then
    # initialize the Fourier wall from a least-squares radial correction.
    disk = fit.angular * jv(ring.q, FIRST_DIPOLE)
    grad = fit.angular * jvp(ring.q, FIRST_DIPOLE)
    pool = []
    for j in range(count):
        d = rng.uniform(-0.10, 0.10, COUNT)
        d[0] = rng.uniform(0.055, 0.14)
        d[2] = rng.uniform(-0.15, -0.055)
        ring.factor(d)
        ang = grid(28, rng.random())
        c = ring.field(ang)
        scales, ranks = guard_values(fit.guard @ c)
        field = disk @ c
        dr = grad @ c
        corrections = np.clip(
            -np.real(dr.conj() * field) / np.maximum(abs(dr) ** 2, 1e-12), -0.4, 0.4
        )
        heights = np.linalg.lstsq(fit.basis, corrections, rcond=None)[0]
        score = np.mean(abs(field + dr * (fit.basis @ heights)) ** 2, axis=0) ** 0.5
        good = np.where((scales > 2.8) & (ranks > 0.30))[0]
        if len(good):
            ix = good[np.argmin(score[good])]
            pool.append((score[ix], np.r_[d, ang[ix], heights[:, ix]]))
    pool.sort(key=lambda p: p[0])
    if not pool:
        raise RuntimeError("No eligible search seeds")
    # Choose starts across the ranked pool rather than near-duplicate optima.
    inds = np.linspace(0, min(len(pool) - 1, max(4 * n_start, 15)), n_start, dtype=int)
    print("seed arrays eligible", len(pool), "/", count, flush=True)
    return [pool[j][1] for j in inds]


def optimize(args):
    fit = Fit(args.order, 25, args.samples, args.degree)
    seeds = initialization(fit, args.trials, args.seed, args.starts)
    all_results = []
    for i, x0 in enumerate(seeds):
        lo = np.r_[
            np.full(COUNT, -0.19), x0[COUNT] - 0.85, np.full(len(x0) - COUNT - 1, -0.55)
        ]
        hi = np.r_[
            np.full(COUNT, 0.19), x0[COUNT] + 0.85, np.full(len(x0) - COUNT - 1, 0.55)
        ]
        # The marked positive and negative defects cannot return to a regular ring.
        lo[0] = 0.04
        hi[2] = -0.04
        x0 = np.clip(x0, lo + 1e-9, hi - 1e-9)
        sol = least_squares(
            fit.values,
            x0,
            jac=fit.jacobian,
            bounds=(lo, hi),
            xtol=4e-9,
            ftol=2e-9,
            gtol=3e-8,
            max_nfev=args.iter,
            x_scale="jac",
        )
        fit.evaluate(sol.x)
        print("start/nfev/rms,peak,guard,ratio", i, sol.nfev, fit.metrics, flush=True)
        all_results.append(dict(nfev=sol.nfev, x=sol.x.tolist(), metrics=fit.metrics))
        if args.output:
            Path(args.output).write_text(
                json.dumps(dict(degree=args.degree, results=all_results), indent=2)
                + "\n"
            )
    return min(all_results, key=lambda r: r["metrics"][0])


def polish(args):
    fit = Fit(args.order, max(30, args.degree + 16), args.samples, args.degree)
    seeds = []
    for name in args.polish:
        data = json.loads(Path(name).read_text())
        old_degree = data["degree"]
        if old_degree > args.degree:
            raise ValueError("polish degree must retain the saved harmonics")
        for row in sorted(data["results"], key=lambda r: r["metrics"][0])[
            : args.starts
        ]:
            old = np.array(row["x"])
            x = np.zeros(COUNT + 2 + 2 * args.degree)
            x[: COUNT + 2 + old_degree] = old[: COUNT + 2 + old_degree]
            x[COUNT + 2 + args.degree : COUNT + 2 + args.degree + old_degree] = old[
                COUNT + 2 + old_degree :
            ]
            seeds.append(x)
    rows = []
    n = len(fit.theta)
    for i, x in enumerate(seeds):
        lo = np.r_[
            np.full(COUNT, -0.19), x[COUNT] - 1.2, np.full(len(x) - COUNT - 1, -0.55)
        ]
        hi = np.r_[
            np.full(COUNT, 0.19), x[COUNT] + 1.2, np.full(len(x) - COUNT - 1, 0.55)
        ]
        lo[0], hi[2] = 0.04, -0.04
        bounds = np.c_[lo, hi]
        full_basis = np.zeros((n, len(x)))
        full_basis[:, COUNT + 1 :] = fit.basis
        wall = LinearConstraint(full_basis, -0.16 * FIRST_DIPOLE, 0.16 * FIRST_DIPOLE)

        def objective(x):
            v = fit.values(x)[: 2 * n]
            return 0.5 * v.dot(v), fit.der[: 2 * n].T @ v

        def inequalities(x):
            fit.evaluate(x)
            return np.asarray(fit.metrics[2:]) - [3.01, 0.352]

        def constraint_jac(x):
            fit.evaluate(x)
            return fit.guard_der

        if args.maximum:
            fit.evaluate(x)
            initial = np.r_[x, fit.metrics[1] ** 2 + 1e-8]
            full_wall = LinearConstraint(
                np.column_stack((full_basis, np.zeros(n))), wall.lb, wall.ub
            )

            def peak_constraints(y):
                fit.evaluate(y[:-1])
                return np.r_[
                    np.asarray(fit.metrics[2:]) - [3.01, 0.352],
                    y[-1] - abs(fit.complex_values) ** 2,
                ]

            def peak_jacobian(y):
                fit.evaluate(y[:-1])
                gs = -2 * np.real(
                    fit.complex_values.conj()[:, None] * fit.complex_jacobian
                )
                return np.column_stack(
                    (np.vstack((fit.guard_der, gs)), np.r_[0, 0, np.ones(n)])
                )

            unit = np.r_[np.zeros(len(x)), 1.0]
            opt = minimize(
                lambda y: (y[-1], unit),
                initial,
                jac=True,
                method="SLSQP",
                bounds=np.vstack((bounds, [0.0, 100.0])),
                constraints=(
                    full_wall,
                    dict(type="ineq", fun=peak_constraints, jac=peak_jacobian),
                ),
                options=dict(maxiter=args.iter, ftol=2e-12),
            )
            selected = opt.x[:-1]
        else:
            opt = minimize(
                objective,
                x,
                jac=True,
                method="SLSQP",
                bounds=bounds,
                constraints=(
                    wall,
                    dict(type="ineq", fun=inequalities, jac=constraint_jac),
                ),
                options=dict(maxiter=args.iter, ftol=2e-12),
            )
            selected = opt.x
        fit.evaluate(selected)
        print(
            "polish start/iterations/status/RMS,peak,guard,ratio",
            i,
            opt.nit,
            opt.message,
            fit.metrics,
            flush=True,
        )
        rows.append(dict(nfev=opt.nfev, metrics=fit.metrics, x=selected.tolist()))
        if args.output:
            Path(args.output).write_text(
                json.dumps(dict(degree=args.degree, results=rows), indent=2) + "\n"
            )


def verify(x, degree):
    print("geometry and Fourier coefficients", x, flush=True)
    for order in (18, 26, 34):
        ring = NativeRing(order, 48)
        ring.factor(x[:COUNT])
        coef = ring.field(x[COUNT : COUNT + 1])[:, 0]
        t = grid(1001, 0.49)
        r = (FIRST_DIPOLE + wall_basis(t, degree) @ x[COUNT + 1 :]) / K
        z = r * np.exp(1j * t)
        direct = ring.direct(z)
        ef = np.exp(1j * t[:, None] * ring.q)
        guard = ef @ (coef * jv(ring.q, 1.84))
        central = np.sum(ef * jv(ring.q, K * r[:, None]) * coef, axis=1)
        rr, trace = best_radial_trace(K, coef, t)
        roots = vortices(ring, count=768)
        disk_nodes = (
            CENTERS[:, None] + ring.radii[:, None] * np.exp(1j * grid(143, 0.239))
        ).ravel()
        refl = min(
            np.linalg.norm(x[:COUNT] - x[(j - np.arange(COUNT)) % COUNT])
            for j in range(COUNT)
        )
        print(
            "order,walls min-max, RMS,max; radial optimum rms,max; guard,ratio; vortices +/-; direct agreement, native wall, reflection discrepancy",
            order,
            min(r),
            max(r),
            np.mean(abs(direct) ** 2) ** 0.5,
            max(abs(direct)),
            np.mean(abs(trace) ** 2) ** 0.5,
            max(abs(trace)),
            *guard_values(guard),
            np.count_nonzero(roots[:, 2] > 0),
            np.count_nonzero(roots[:, 2] < 0),
            max(abs(direct - central)),
            max(abs(ring.direct(disk_nodes))),
            refl,
            flush=True,
        )


def point_source_audit(x, degree, disk_count, insert_count):
    alpha = x[COUNT]
    radius = BASE * (1 + x[:COUNT])

    def candidate(theta):
        return (
            np.exp(1j * theta)
            * (FIRST_DIPOLE + wall_basis(theta, degree) @ x[COUNT + 1 :])
            / K
        )

    def incident(z):
        return np.exp(1j * K * np.real(z * np.exp(-1j * alpha)))

    def kernel(z, sources):
        return hankel1(0, K * abs(z[:, None] - sources[None, :]))

    def disks(count, offset, fraction):
        return (
            CENTERS[:, None]
            + radius[:, None] * fraction * np.exp(1j * grid(count, offset))
        ).ravel()

    def solve(augmented):
        nodes = disks(2 * disk_count, 0.23, 1.0)
        sources = disks(disk_count, 0.84, 0.69)
        if augmented:
            nodes = np.r_[nodes, candidate(grid(2 * insert_count, 0.38))]
            sources = np.r_[sources, 0.83 * candidate(grid(insert_count, 0.73))]
        weights = lstsq(
            kernel(nodes, sources), -incident(nodes), cond=3e-14, lapack_driver="gelsd"
        )[0]
        return sources, weights

    def far(solution):
        sources, weights = solution
        omega = grid(1800, 0.31)
        return (
            np.exp(-1j * K * np.real(np.exp(-1j * omega[:, None]) * sources[None, :]))
            @ weights
        )

    def total(solution, z):
        sources, weights = solution
        return incident(z) + kernel(z, sources) @ weights

    native = solve(False)
    augmented = solve(True)
    wall = candidate(grid(1001, 0.49))
    disk_tests = disks(107, 0.59, 1.0)
    trace = total(native, wall)
    u = far(native)
    relative = np.linalg.norm(far(augmented) - u) / np.linalg.norm(u)
    print(
        "point sources per disk/insert, native RMS/max, relative far L2, native wall, augmented disk and insert max residuals",
        disk_count,
        insert_count,
        np.mean(abs(trace) ** 2) ** 0.5,
        max(abs(trace)),
        relative,
        max(abs(total(native, disk_tests))),
        max(abs(total(augmented, disk_tests))),
        max(abs(total(augmented, wall))),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--order", type=int, default=11)
    p.add_argument("--samples", type=int, default=56)
    p.add_argument("--degree", type=int, default=7)
    p.add_argument("--trials", type=int, default=180)
    p.add_argument("--starts", type=int, default=8)
    p.add_argument("--iter", type=int, default=150)
    p.add_argument("--seed", type=int, default=19421)
    p.add_argument("--output")
    p.add_argument("--verify")
    p.add_argument("--point-sources", action="store_true")
    p.add_argument("--polish", nargs="+")
    p.add_argument("--maximum", action="store_true")
    args = p.parse_args()
    if args.verify:
        data = json.loads(Path(args.verify).read_text())
        best = min(
            data["results"], key=lambda r: r["metrics"][1 if args.maximum else 0]
        )
        verify(np.array(best["x"]), data["degree"])
        if args.point_sources:
            for nd, nc in [(48, 132), (64, 188)]:
                point_source_audit(np.array(best["x"]), data["degree"], nd, nc)

    elif args.polish:
        polish(args)
    else:
        optimize(args)
