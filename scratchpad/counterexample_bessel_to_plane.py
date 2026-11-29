"""Continue two distinct Dirichlet walls from a Bessel beam to a plane wave.

Example: OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_bessel_to_plane.py
All lengths are in units with k=1. The common Hankel field is a search ansatz.
The two independent source fits at the endpoint are a forward consistency check.
"""

import argparse
import numpy as np
from scipy import linalg, optimize, special

A, B = special.jn_zeros(1, 2)
MIN_GAP = 0.8


class TwoWalls:
    def __init__(self, order, points, offset=0.0, wave_order=None):
        self.order = order
        self.theta = 2 * np.pi * (np.arange(points) + offset) / points
        freq = np.arange(1, order + 1)
        arg = self.theta[:, None] * freq
        self.shape = (
            np.column_stack([np.cos(arg), np.sin(arg)]) / np.tile(freq, 2) ** 1.5
        )
        self.gap_shape = np.column_stack([np.ones(points), self.shape])
        self.wave_order = order if wave_order is None else wave_order
        self.modes = np.arange(1 - self.wave_order, self.wave_order + 2)
        self.angular = np.exp(1j * self.theta[:, None] * self.modes)
        self.norm = special.hankel1(np.abs(self.modes), A)
        self.inc_modes = np.arange(-48, 49)
        self.inc_angular = np.exp(
            1j * self.theta[:, None] * self.inc_modes
        ) * 1j ** np.abs(self.inc_modes)

    @property
    def size(self):
        return 4 * self.order + 1 + 2 * len(self.modes)

    def radii(self, params):
        m = 2 * self.order
        inner = A * np.exp(self.shape @ params[:m])
        free_gap = (B - A - MIN_GAP) * np.exp(self.gap_shape @ params[m : 2 * m + 1])
        return inner, inner + MIN_GAP + free_gap

    def incident(self, r, t):
        if t == 1:
            c = np.cos(self.theta)
            field = np.exp(1j * r * c)
            return field, 1j * c * field
        # Jacobi--Anger expansion of the chiral Poisson-weighted angular density.
        # For the radii encountered below, 48 comfortably resolves the incident wave.
        if np.max(r) > 18:
            raise ValueError("Increase incident expansion order for these radii")
        m = np.arange(50)
        j = special.jv(m, r[:, None])
        dj = np.column_stack([-j[:, 1], (j[:, :-2] - j[:, 2:]) / 2])
        ell = np.abs(self.inc_modes)
        angular = self.inc_angular * t ** np.abs(self.inc_modes - 1)
        return np.sum(angular * j[:, ell], axis=1), np.sum(angular * dj[:, ell], axis=1)

    def jet(self, r, t, scatter):
        u, ur = self.incident(r, t)
        abs_modes = np.abs(self.modes)
        degrees = np.arange(self.wave_order + 3)
        h = special.hankel1(degrees, r[:, None])
        dh = np.column_stack([-h[:, 1], (h[:, :-2] - h[:, 2:]) / 2])
        scaled = self.angular / self.norm
        waves = scaled * h[:, abs_modes]
        return u + waves @ scatter, ur + (scaled * dh[:, abs_modes]) @ scatter, waves

    def system(self, params, t):
        m = 2 * self.order
        inner, outer = self.radii(params)
        real, imag = np.split(params[2 * m + 1 :], 2)
        scatter = real + 1j * imag
        inside, dr_in, h_in = self.jet(inner, t, scatter)
        outside, dr_out, h_out = self.jet(outer, t, scatter)
        dr_inner = inner[:, None] * self.shape
        dr_gap = (outer - inner - MIN_GAP)[:, None] * self.gap_shape
        nz = len(inner)
        jin = np.column_stack(
            [dr_in[:, None] * dr_inner, np.zeros((nz, m + 1)), h_in, 1j * h_in]
        )
        jout = np.column_stack(
            [dr_out[:, None] * dr_inner, dr_out[:, None] * dr_gap, h_out, 1j * h_out]
        )
        residual = np.r_[inside, outside]
        jac = np.vstack([jin, jout])
        return np.r_[residual.real, residual.imag], np.vstack([jac.real, jac.imag])

    def fit(self, x, t, iterations, inner_limit=0.27, gap_limit=0.55):
        m = 2 * self.order
        limit = np.r_[
            np.full(m, inner_limit),
            np.full(m + 1, gap_limit),
            np.full(2 * len(self.modes), np.inf),
        ]
        cache = {}

        def compute(p):
            if "x" not in cache or not np.array_equal(p, cache["x"]):
                cache["x"] = p.copy()
                cache["val"] = self.system(p, t)
            return cache["val"]

        result = optimize.least_squares(
            lambda p: compute(p)[0],
            x,
            jac=lambda p: compute(p)[1],
            bounds=(-limit, limit),
            method="trf",
            x_scale="jac",
            max_nfev=iterations,
            ftol=1e-11,
            xtol=1e-11,
            gtol=1e-11,
        )
        return result.x, result.nfev, np.count_nonzero(result.active_mask)


def sources_check(x, n, source_count, fraction):
    """Two separate outgoing point-source Dirichlet fits, tested on shifted nodes."""
    train = TwoWalls(n, 3 * source_count)
    test = TwoWalls(n, 4 * source_count + 1, 0.37)
    origin = TwoWalls(n, source_count, 0.23)
    receiver = np.exp(2j * np.pi * np.arange(361) / 361)
    far, wall_errors = [], []
    for i in range(2):

        def wall(grid):
            return grid.radii(x)[i] * np.exp(1j * grid.theta)

        src = fraction * wall(origin)

        def kernel(z):
            return special.hankel1(0, np.abs(z[:, None] - src[None, :]))

        z = wall(train)
        density = linalg.lstsq(kernel(z), -np.exp(1j * z.real), cond=1e-13)[0]
        y = wall(test)
        wall_errors.append(np.max(abs(np.exp(1j * y.real) + kernel(y) @ density)))
        far.append(np.exp(-1j * (receiver[:, None] * src.conjugate()).real) @ density)
    # The common 2D far-field normalization cancels in this relative L2 ratio.
    gap = np.linalg.norm(far[0] - far[1]) / max(
        np.linalg.norm(far[0]), np.linalg.norm(far[1])
    )
    return gap, *wall_errors


def run(order, wave_order, levels, steps, save, inner_limit, gap_limit):
    train = TwoWalls(order, max(109, 6 * wave_order + 1), wave_order=wave_order)
    test = TwoWalls(order, max(377, 12 * wave_order + 1), 0.314, wave_order)
    params = np.zeros(train.size)
    for t in levels:
        params, used, active = train.fit(params, t, steps, inner_limit, gap_limit)
        real, imag = np.split(test.system(params, t)[0], 2)
        magnitude = np.abs(real + 1j * imag)
        inner, outer = test.radii(params)
        print(
            f"t={t:.3f} evaluations={used:3d} active_bounds={active:2d} "
            f"wall_rms={np.sqrt(np.mean(magnitude**2)):.7g} wall_max={magnitude.max():.7g} "
            f"min_gap={min(outer - inner):.5f}",
            flush=True,
        )

    if save:
        np.savez(save, params=params, order=order, wave_order=wave_order, t=levels[-1])
    for count, fraction in [(140, 0.84), (210, 0.89), (300, 0.91), (430, 0.92)]:
        difference, first_error, second_error = sources_check(
            params, order, count, fraction
        )
        print(
            f"sources={count} relative_far_field={difference:.10g} "
            f"forward_wall_max={first_error:.3g}, {second_error:.3g}",
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--order", type=int, default=8, help="Fourier order of each radial graph"
    )
    parser.add_argument(
        "--wave-order", type=int, default=17, help="Outgoing sidebands about mode 1"
    )
    parser.add_argument(
        "--levels",
        type=float,
        nargs="+",
        default=[
            0,
            0.015,
            0.03,
            0.06,
            0.10,
            0.15,
            0.20,
            0.27,
            0.36,
            0.50,
            0.70,
            0.90,
            1,
        ],
    )
    parser.add_argument("--steps", type=int, default=90)
    parser.add_argument("--inner-limit", type=float, default=0.27)
    parser.add_argument("--gap-limit", type=float, default=0.55)
    parser.add_argument(
        "--save", help="Optional NumPy archive for the endpoint coefficients"
    )
    args = parser.parse_args()
    if (
        min(args.order, args.wave_order, args.steps, args.inner_limit, args.gap_limit)
        <= 0
    ):
        parser.error("orders, steps and coefficient limits must be positive")
    if (
        args.levels[0] < 0
        or args.levels[-1] != 1
        or any(right <= left for left, right in zip(args.levels, args.levels[1:]))
    ):
        parser.error("use increasing illumination levels in [0, 1] ending at 1")
    run(
        args.order,
        args.wave_order,
        args.levels,
        args.steps,
        args.save,
        args.inner_limit,
        args.gap_limit,
    )
