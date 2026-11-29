"""Simultaneous shape control of seven separated sound-soft owners and a free zero wall.

Reproduce with OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_peripheral_shapes.py.
"""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.special import hankel1
from scipy.linalg import lu_factor, lu_solve, svdvals
from scipy.optimize import least_squares
from counterexample_all_radius_wall_search import wall_basis, grid, guard_values
from counterexample_asymmetric_ring import CENTERS, COUNT, BASE, K
from counterexample_ring_doublet import FIRST_DIPOLE

HERE = Path(__file__).parent
DIRECTION_AND_WALL = np.array(
    json.loads((HERE / "counterexample_seven_radius_candidates.json").read_text())[
        "results"
    ][0]["x"]
)
R0 = BASE * (1 + DIRECTION_AND_WALL[:COUNT])
ALPHA = DIRECTION_AND_WALL[COUNT]
LIMIT = 0.16


def polar_basis(t, degree):
    # Interleaving harmonics allows one design to warm-start the next degree.
    out = np.ones((len(t), 1 + 2 * degree))
    phase = t[:, None] * np.arange(1, degree + 1)
    out[:, 1::2], out[:, 2::2] = np.cos(phase), np.sin(phase)
    return out


def incident(z):
    return np.exp(1j * K * np.real(z * np.exp(-1j * ALPHA)))


def kernels(z, sources, direction=None):
    dz = z[:, None] - sources
    d = abs(dz)
    kernel = hankel1(0, K * d)
    if direction is None:
        return kernel
    grad = -K * hankel1(1, K * d) * np.real(dz.conj() * direction[:, None]) / d
    return kernel, grad


class Model:
    def __init__(
        self,
        degree,
        owner_n,
        angles,
        source_ratio=0.60,
        wall_degree=18,
        owner_offset=0.21,
        observation_offset=0.19,
        anchor_mode="dipole",
        anchor_weight=2.0,
    ):
        self.degree = degree
        self.owner_n = owner_n
        self.wall_degree = wall_degree
        self.anchor_mode = anchor_mode
        self.anchor_weight = anchor_weight
        self.width = 2 * degree + 1
        self.outer = COUNT * self.width
        source_base = np.exp(1j * grid(owner_n, 0.69))
        self.sources = (
            CENTERS[:, None] + source_ratio * R0[:, None] * source_base
        ).ravel()
        owner_t = grid(owner_n, owner_offset)
        self.B = polar_basis(owner_t, degree)
        self.owner_rad = np.exp(1j * owner_t)
        self.t = grid(angles, observation_offset)
        self.rad = np.exp(1j * self.t)
        self.wall_basis = wall_basis(self.t, wall_degree)
        self.guard_t = grid(48, 0.378)
        self.guard_z = (1.84 / K) * np.exp(1j * self.guard_t)
        self.projection = np.exp(1j * np.array([-1, 1])[:, None] * self.guard_t) / len(
            self.guard_t
        )
        self.guard_kernel = kernels(self.guard_z, self.sources)
        self.reference_guard = None
        self.last = None

    def points(self, coefs, basis, directions):
        raw = coefs @ basis.T / LIMIT
        sat = np.tanh(raw)
        z = CENTERS[:, None] + R0[:, None] * (1 + LIMIT * sat) * directions
        return z.ravel(), R0[:, None] * (1 - sat**2)

    def evaluate(self, x):
        if self.last is not None and np.array_equal(x, self.last):
            return
        self.last = x.copy()
        mat = x[: self.outer].reshape(COUNT, self.width)
        owner, dr = self.points(mat, self.B, self.owner_rad)
        owner_direction = np.tile(self.owner_rad, COUNT)
        A, dA = kernels(owner, self.sources, owner_direction)
        lu = lu_factor(A)
        wave = incident(owner)
        weights = lu_solve(lu, -wave)
        incident_direction = (
            1j * K * np.real(owner_direction * np.exp(-1j * ALPHA)) * wave
        )
        owner_grad = incident_direction + dA @ weights
        rhs = np.zeros((len(owner), self.outer), complex)
        for j in range(COUNT):
            r = slice(j * self.owner_n, (j + 1) * self.owner_n)
            cols = slice(j * self.width, (j + 1) * self.width)
            rhs[r, cols] = -((owner_grad[r] * dr[j])[:, None] * self.B)
        dw = lu_solve(lu, rhs)
        radius = (FIRST_DIPOLE + self.wall_basis @ x[self.outer :]) / K
        z = radius * self.rad
        A, dA = kernels(z, self.sources, self.rad)
        wave = incident(z)
        u = wave + A @ weights
        ugrad = 1j * K * np.real(self.rad * np.exp(-1j * ALPHA)) * wave + dA @ weights
        jac = np.column_stack((A @ dw, (ugrad / K)[:, None] * self.wall_basis))
        guard = incident(self.guard_z) + self.guard_kernel @ weights
        if self.reference_guard is None:
            self.reference_guard = self.projection @ guard
        # These two complex modes keep the traveling wave large in both internal quadratures.
        anchor = self.projection @ guard - self.reference_guard
        anchor_jac = np.zeros((2, len(x)), complex)
        anchor_jac[:, : self.outer] = self.projection @ self.guard_kernel @ dw
        if self.anchor_mode == "guard":
            fields = np.array([guard.real, guard.imag])
            cov = fields @ fields.T / len(guard)
            eig, basis = np.linalg.eigh(cov)
            gderiv = self.guard_kernel @ dw
            total = np.sqrt(eig.sum())
            ratio = np.sqrt(eig[0] / eig[1])
            projections = basis.T @ fields
            pd = np.array(
                [
                    basis[0, j] * gderiv.real + basis[1, j] * gderiv.imag
                    for j in range(2)
                ]
            )
            deig = 2 * np.einsum("jn,jnp->jp", projections, pd) / len(guard)
            dtotal = deig.sum(axis=0) / (2 * total)
            dratio = 0.5 * ratio * (deig[0] / eig[0] - deig[1] / eig[1])
            anchor = np.minimum(np.array([total - 3.01, 3 * (ratio - 0.352)]), 0)
            anchor_jac[:] = 0
            if anchor[0] < 0:
                anchor_jac[0, : self.outer] = dtotal
            if anchor[1] < 0:
                anchor_jac[1, : self.outer] = 3 * dratio
        residual = np.r_[u / np.sqrt(len(u)), self.anchor_weight * anchor]
        J = np.vstack((jac / np.sqrt(len(u)), self.anchor_weight * anchor_jac))
        self.residual = np.r_[residual.real, residual.imag]
        self.jac = np.vstack((J.real, J.imag))
        self.weights = weights
        self.field = u
        self.guard = guard
        self.radius = radius
        self.anchor = anchor

    def value(self, x):
        self.evaluate(x)
        return self.residual

    def derivative(self, x):
        self.evaluate(x)
        return self.jac

    def metrics(self):
        e, rank = guard_values(self.guard)
        return [
            np.linalg.norm(self.field) / np.sqrt(len(self.field)),
            max(abs(self.field)),
            e,
            rank,
        ]

    def verify(self, x, tests=233):
        self.evaluate(x)
        mat = x[: self.outer].reshape(COUNT, self.width)
        tt = grid(tests, 0.797)
        r, _ = self.points(mat, polar_basis(tt, self.degree), np.exp(1j * tt))
        trace = np.concatenate(
            [
                incident(a) + kernels(a, self.sources) @ self.weights
                for a in np.array_split(r, 15)
            ]
        )
        return self.metrics() + [max(abs(trace)), min(self.radius), max(self.radius)]


def zero_init(degree, wall_degree, previous=None):
    wall = np.zeros(1 + 2 * wall_degree)
    raw = DIRECTION_AND_WALL[COUNT + 1 :]
    d0 = (len(raw) - 1) // 2
    wall[: min(d0, wall_degree) + 1] = raw[: min(d0, wall_degree) + 1]
    wall[wall_degree + 1 : wall_degree + 1 + min(d0, wall_degree)] = raw[
        d0 + 1 : d0 + 1 + min(d0, wall_degree)
    ]
    owner = np.zeros((COUNT, 2 * degree + 1))
    if previous is not None:
        old = np.array(previous["outer"])
        owner[:, : old.shape[1]] = old
        wall = np.array(previous["wall"])
    return np.r_[owner.ravel(), wall]


def configure(family):
    global COUNT, CENTERS, BASE, K, R0, ALPHA, DIRECTION_AND_WALL
    if family == "seven":
        COUNT = 7
        CENTERS = np.exp(2j * np.pi * np.arange(COUNT) / COUNT)
        BASE = 0.68 * np.sin(np.pi / COUNT)
        K = 8.9427588342
        DIRECTION_AND_WALL = np.array(
            json.loads(
                (HERE / "counterexample_seven_radius_candidates.json").read_text()
            )["results"][0]["x"]
        )
        ALPHA = DIRECTION_AND_WALL[COUNT]
        R0 = BASE * (1 + DIRECTION_AND_WALL[:COUNT])
        return
    from counterexample_ring_doublet import set_count, DiskRing, best_radial_trace

    COUNT = 13
    CENTERS = np.exp(2j * np.pi * np.arange(COUNT) / COUNT)
    BASE = 0.8 * np.sin(np.pi / COUNT)
    R0 = np.full(COUNT, BASE)
    K = 12.092744389588
    ALPHA = 0.38 * np.pi / COUNT
    set_count(COUNT)
    ring = DiskRing(0.8, 32, K)
    ring.illuminate(ALPHA)
    t = grid(384, 0.0)
    r, _ = best_radial_trace(K, ring.center_coefficients(36), t)
    wall = np.linalg.lstsq(wall_basis(t, 18), K * r - FIRST_DIPOLE, rcond=None)[0]
    DIRECTION_AND_WALL = np.r_[np.zeros(COUNT), ALPHA, wall]


def run(args):
    global LIMIT
    LIMIT = args.limit
    configure(args.family)
    prior = None
    if args.input:
        prior = json.loads(Path(args.input).read_text())[-1]
    records = []
    for degree in args.degrees:
        model = Model(
            degree,
            args.nodes,
            args.angles,
            wall_degree=args.wall_degree,
            anchor_mode=args.anchor,
            anchor_weight=args.anchor_weight,
        )
        x0 = zero_init(degree, args.wall_degree)
        model.evaluate(x0)
        baseline = model.metrics()
        x = zero_init(degree, args.wall_degree, prior)
        model.evaluate(x)
        # Fixed positive distances follow from the hard 16% radial bound. Coefficient
        # caps keep increasingly fine controls from creating nearly singular profiles.
        caps = np.tile(
            np.r_[
                0.94 * LIMIT,
                np.repeat(1.065 * LIMIT / np.sqrt(np.arange(1, degree + 1)), 2),
            ],
            COUNT,
        )
        wcaps = np.r_[0.36, np.full(2 * args.wall_degree, 0.36)]
        caps = np.r_[caps, wcaps]
        fit = least_squares(
            model.value,
            x,
            jac=model.derivative,
            bounds=(-caps, caps),
            max_nfev=args.iterations,
            ftol=2e-9,
            xtol=2e-9,
            gtol=1e-9,
            x_scale="jac",
            verbose=0,
        )
        model.evaluate(fit.x)
        sv = svdvals(model.jac)
        metrics = model.metrics()
        mat = fit.x[: model.outer].reshape(COUNT, model.width)
        print(
            "degree/nfev/base/train/jac sv counts >1e-4,1e-7 / anchor",
            degree,
            fit.nfev,
            baseline,
            metrics,
            int(sum(sv > 1e-4)),
            int(sum(sv > 1e-7)),
            np.max(abs(model.anchor)),
            flush=True,
        )
        record = {
            "degree": degree,
            "limit": LIMIT,
            "family": args.family,
            "outer": mat.tolist(),
            "wall": fit.x[model.outer :].tolist(),
            "metrics": metrics,
            "nfev": fit.nfev,
        }
        records.append(record)
        prior = record
        if args.output:
            Path(args.output).write_text(json.dumps(records, indent=2) + "\n")
        for nodes, ratio in [
            (args.nodes, 0.60),
            (args.nodes + 10, 0.62),
            (args.nodes + 22, 0.68),
        ]:
            v = Model(
                degree,
                nodes,
                384,
                source_ratio=ratio,
                wall_degree=args.wall_degree,
                owner_offset=0.543,
                observation_offset=0.731,
            )
            print(
                "fixed geometry, nodes/ratio/RMS/max/guard/rank/native BC/range",
                nodes,
                ratio,
                *v.verify(fit.x),
                flush=True,
            )


def physical_audit(record, n, ratio, insert_n):
    from scipy.linalg import lstsq
    from counterexample_ring_doublet import vortices

    configure(record.get("family", "seven"))
    limit = record.get("limit", 0.16)
    d = record["degree"]
    co = np.array(record["outer"])
    wall = np.array(record["wall"])
    wc = (len(wall) - 1) // 2

    def radii(t):
        return R0[:, None] * (1 + limit * np.tanh(co @ polar_basis(t, d).T / limit))

    def outer(t, fraction=1):
        return (CENTERS[:, None] + fraction * radii(t) * np.exp(1j * t)).ravel()

    def add(t, fraction=1):
        return fraction * (FIRST_DIPOLE + wall_basis(t, wc) @ wall) / K * np.exp(1j * t)

    def fit(augmented):
        z = outer(grid(2 * n, 0.283))
        y = outer(grid(n, 0.773), ratio)
        if augmented:
            z = np.r_[z, add(grid(2 * insert_n, 0.371))]
            y = np.r_[y, add(grid(insert_n, 0.631), 0.75)]
        w = lstsq(kernels(z, y), -incident(z), cond=3e-14, lapack_driver="gelsd")[0]
        return y, w

    def total(pair, z):
        y, w = pair
        return np.concatenate(
            [
                incident(b) + kernels(b, y) @ w
                for b in np.array_split(z, max(1, len(z) // 60))
            ]
        )

    def far(pair):
        y, w = pair
        t = grid(1513, 0.35)
        return np.exp(-1j * K * np.real(np.exp(-1j * t[:, None]) * y[None, :])) @ w

    y, w = base = fit(False)
    updated = fit(True)
    a = far(base)
    b = far(updated)
    t = grid(1079, 0.572)
    U = total(base, add(t))
    G = total(base, 1.84 / K * np.exp(1j * t))
    owners = outer(grid(137, 0.153))
    boundary = max(abs(total(base, owners)))
    newbc = max(abs(total(updated, np.r_[owners, add(grid(437, 0.532))])))

    class Center:
        k = K

        def center_coefficients(self, L):
            modes = np.arange(-L, L + 1)
            return (1j**modes) * np.exp(-1j * modes * ALPHA) + (
                hankel1(modes, K * abs(y)[:, None])
                * np.exp(-1j * np.angle(y)[:, None] * modes)
            ).T @ w

    from counterexample_ring_doublet import best_radial_trace

    roots = vortices(Center(), count=576)
    free, rtrace = best_radial_trace(
        K, Center().center_coefficients(48), grid(413, 0.217)
    )
    print(
        "unrestricted per-ray wall, RMS and maximum",
        np.mean(abs(rtrace) ** 2) ** 0.5,
        max(abs(rtrace)),
        flush=True,
    )
    print(
        "physical audit: RMS max guard rank relative-far, native/augmented BC, positive/negative roots, minimum Jacobian-angle sine",
        np.mean(abs(U) ** 2) ** 0.5,
        max(abs(U)),
        *guard_values(G),
        np.linalg.norm(a - b) / np.linalg.norm(a),
        boundary,
        newbc,
        sum(roots[:, 2] > 0),
        sum(roots[:, 2] < 0),
        min(roots[:, 3]),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--degrees", nargs="+", type=int, default=[1, 2, 3, 4])
    p.add_argument("--nodes", type=int, default=27)
    p.add_argument("--angles", type=int, default=64)
    p.add_argument("--wall-degree", type=int, default=18)
    p.add_argument("--iterations", type=int, default=85)
    p.add_argument("--family", choices=["seven", "thirteen"], default="seven")
    p.add_argument("--anchor-weight", type=float, default=2.0)
    p.add_argument("--limit", type=float, default=0.16)
    p.add_argument("--anchor", choices=["guard", "dipole"], default="dipole")
    p.add_argument("--input")
    p.add_argument("--output")
    p.add_argument("--audit")
    p.add_argument("--index", type=int, default=1)
    p.add_argument("--source-counts", type=int, nargs="+", default=[72, 96])
    args = p.parse_args()
    if args.audit:
        record = json.loads(Path(args.audit).read_text())[args.index]
        for n in args.source_counts:
            print("sources per owner", n, flush=True)
            physical_audit(record, n, 0.80, n + 18)
    else:
        run(args)
