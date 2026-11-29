"""Check a smooth thirteen-scatterer candidate by a combined-field boundary integral.

Use an even number of nodes on each component. The logarithmic part is integrated
by its Fourier coefficients (Kress quadrature). No interior point sources are used.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, special


def grid(n, offset=0):
    return (np.arange(n) + offset) * (2 * np.pi / n)


def outgoing(order, x):
    if order == 0:
        return special.j0(x) + 1j * special.y0(x)
    return special.j1(x) + 1j * special.y1(x)


class Boundary:
    def __init__(self, points):
        self.points = np.asarray(points)
        n = len(points)
        if n % 2:
            raise ValueError("Logarithmic quadrature requires an even mesh")
        modes = np.fft.fftfreq(n, 1 / n)
        coeff = np.fft.fft(points)
        derivative = np.fft.ifft(1j * modes * coeff)
        second = np.fft.ifft(-(modes**2) * coeff)
        self.speed = abs(derivative)
        self.normal = -1j * derivative / self.speed
        self.curvature = -(second * self.normal.conjugate()).real / self.speed**2
        self.weight = self.speed * (2 * np.pi / n)


def matrix_block(x, curve, k, same=False):
    # The combined field is D mu - i k S mu, with outward source normals.
    y = curve.points
    delta = x[:, None] - y
    dist = abs(delta)
    if same:
        np.fill_diagonal(dist, 1)
    projection = (delta * curve.normal.conjugate()).real / dist
    single = 0.25j * outgoing(0, k * dist)
    double = 0.25j * k * outgoing(1, k * dist) * projection
    ordinary = double - 1j * k * single
    if not same:
        return ordinary * curve.weight

    n = len(y)
    diff = (np.arange(n)[:, None] - np.arange(n)) % n
    modes = abs(np.fft.fftfreq(n, 1 / n))
    log_coeff = np.zeros(n)
    log_coeff[1:] = -1 / modes[1:]
    weights = (2 * np.pi) * np.fft.ifft(log_coeff).real
    log_arg = (2 * np.sin(np.pi * np.arange(n) / n)) ** 2
    log_arg[0] = 1
    singular = (
        -k * special.j1(k * dist) * projection + 1j * k * special.j0(k * dist)
    ) / (4 * np.pi)
    np.fill_diagonal(singular, 1j * k / (4 * np.pi))
    smooth = ordinary - singular * np.log(log_arg[diff])
    single_diagonal = 0.25j - (np.euler_gamma + np.log(k * curve.speed / 2)) / (
        2 * np.pi
    )
    np.fill_diagonal(smooth, -curve.curvature / (4 * np.pi) - 1j * k * single_diagonal)
    result = smooth * curve.weight + weights[diff] * singular * curve.speed
    result[np.diag_indices(n)] += 0.5
    return result


class Scattering:
    def __init__(self, boundaries, k, alpha, difference_data=None):
        self.boundaries = boundaries
        self.k = k
        self.alpha = alpha
        positions = np.concatenate([b.points for b in boundaries])
        matrix = np.block(
            [
                [
                    matrix_block(target.points, source, k, target is source)
                    for source in boundaries
                ]
                for target in boundaries
            ]
        )
        rhs = -self.incident(positions)
        partitions = np.cumsum([len(b.points) for b in boundaries[:-1]])
        if difference_data is None:
            self.densities = np.split(
                linalg.solve(matrix, rhs, check_finite=False), partitions
            )
        else:
            weights = linalg.solve(
                matrix, np.column_stack([rhs, difference_data]), check_finite=False
            )
            self.densities = np.split(weights[:, 0], partitions)
            self.difference_densities = np.split(weights[:, 1], partitions)

    def incident(self, z):
        return np.exp(1j * self.k * (z * np.exp(-1j * self.alpha)).real)

    def total(self, z):
        u = self.incident(z)
        for curve, density in zip(self.boundaries, self.densities):
            u += matrix_block(z, curve, self.k) @ density
        return u

    def far(self, t, densities=None):
        direction = np.exp(-1j * t[:, None])
        result = np.zeros(len(t), complex)
        for curve, density in zip(
            self.boundaries, self.densities if densities is None else densities
        ):
            phase = np.exp(-1j * self.k * (direction * curve.points).real)
            factor = -1j * self.k * (1 + (direction * curve.normal).real)
            result += 0.25j * (phase * factor) @ (curve.weight * density)
        return result


def disk_check():
    k, radius, alpha = 3.2, 1.3, 0.19
    disk = Boundary(radius * np.exp(1j * grid(80, 0.19)))
    sol = Scattering([disk], k, alpha)
    t = grid(181, 0.31)
    m = np.arange(-42, 43)
    ratio = special.jv(m, k * radius) / special.hankel1(m, k * radius)
    exact = -np.exp(1j * (t[:, None] - alpha) * m) @ ratio
    far_error = max(abs(sol.far(t) - exact))
    r = 2.1
    scattered = -np.exp(1j * (t[:, None] - alpha) * m) @ (
        (1j**m) * ratio * special.hankel1(m, k * r)
    )
    err = max(
        abs(
            sol.total(r * np.exp(1j * t)) - sol.incident(r * np.exp(1j * t)) - scattered
        )
    )
    if max(far_error, err) > 1e-10:
        raise ArithmeticError((far_error, err))
    return far_error, err


def candidate_geometry(record, n, offset):
    # The numerical state defines the native radial walls and the extra wall.
    # Form the geometry here from its coefficients, independently of the fit.
    count = 13
    k = 12.092744389588
    alpha = 0.38 * np.pi / count
    if record.get("family") != "thirteen":
        raise ValueError("Expected the thirteen-body family")
    t = grid(n, offset)
    centers = np.exp(1j * grid(count))
    coeff = np.asarray(record["outer"])
    orders = np.arange(1, record["degree"] + 1)
    series = (
        coeff[:, :1]
        + coeff[:, 1::2] @ np.cos(orders[:, None] * t)
        + coeff[:, 2::2] @ np.sin(orders[:, None] * t)
    )
    bound = record["limit"]
    radius = 0.8 * np.sin(np.pi / count) * (1 + bound * np.tanh(series / bound))
    curves = [Boundary(c + r * np.exp(1j * t)) for c, r in zip(centers, radius)]
    wall = np.asarray(record["wall"])

    def insert(theta):
        degree = (len(wall) - 1) // 2
        phase = theta[:, None] * np.arange(1, degree + 1)
        radii = (
            special.jn_zeros(1, 1)[0]
            + wall[0]
            + np.cos(phase) @ wall[1 : 1 + degree]
            + np.sin(phase) @ wall[1 + degree :]
        ) / k
        return radii * np.exp(1j * theta)

    return curves, insert, k, alpha


def comparison(
    record, n, central_n, offset, figure_path=None, currents=False, current_order=13
):
    curves, insert, k, alpha = candidate_geometry(record, n, offset)
    base = Scattering(curves, k, alpha)
    central = Boundary(insert(grid(central_n, offset + 0.113)))
    # The exact difference is an outgoing field with zero data on the shared
    # owners and minus the native total on the new wall. This avoids subtracting
    # two order-one far fields when the residual is very small.
    difference_data = np.r_[
        np.zeros(sum(len(c.points) for c in curves)), -base.total(central.points)
    ]
    augmented = Scattering(curves + [central], k, alpha, difference_data)
    theta = grid(1800, 0.327)
    far = base.far(theta)
    trace = base.total(insert(theta))
    guard = base.total(1.84 / k * np.exp(1j * theta))
    sv = linalg.svdvals(np.stack([guard.real, guard.imag]))
    changed_far = augmented.far(theta) - far
    forced_far = augmented.far(theta, augmented.difference_densities)
    if figure_path or currents:
        radial, slope, value = radial_minima(base, insert(theta), theta)
        signed = (value * slope.conjugate()).imag / abs(slope)
        if currents:
            report_current(theta, radial, slope, signed, value, current_order)
        if figure_path:
            plot_candidate(
                figure_path,
                curves,
                insert(theta),
                theta,
                signed,
                trace,
                far,
                forced_far,
            )
    return dict(
        nodes=n,
        insert_nodes=central_n,
        relative_far=float(np.linalg.norm(changed_far) / np.linalg.norm(far)),
        forced_relative_far=float(np.linalg.norm(forced_far) / np.linalg.norm(far)),
        wall_rms=float(np.sqrt(np.mean(abs(trace) ** 2))),
        wall_max=float(max(abs(trace))),
        guard_rms=float(np.sqrt(np.mean(abs(guard) ** 2))),
        phase_ratio=float(sv[-1] / sv[0]),
        insert_area=float(np.pi * np.mean(abs(insert(theta)) ** 2)),
        max_owner_curvature=float(
            max(np.max(abs(curve.curvature)) for curve in curves)
        ),
    )


def radial_minima(base, wall, theta):
    direction = np.exp(1j * theta)
    radius = abs(wall)
    step = 1e-5 / base.k
    for iteration in range(5):
        value = base.total(radius * direction)
        slope = (
            base.total((radius + step) * direction)
            - base.total((radius - step) * direction)
        ) / (2 * step)
        move = (value * slope.conjugate()).real / abs(slope) ** 2
        if max(abs(move)) < 1e-14 or iteration == 4:
            break
        radius -= move
    return radius, slope, value


def report_current(theta, radius, slope, signed, value, current_order):
    modes = np.fft.fftfreq(len(theta), 1 / len(theta))

    def derivative(v):
        return np.fft.ifft(1j * modes * np.fft.fft(v))

    rp = derivative(radius).real
    phase_prime = (slope.conjugate() * derivative(slope)).imag / abs(slope) ** 2
    linear = (radius + rp**2 / radius) * abs(slope)
    quadratic = rp / radius * phase_prime
    current = linear * signed + quadratic * signed**2
    direct = -(
        value.conjugate()
        * ((radius + rp**2 / radius) * slope - rp / radius * derivative(value))
    ).imag
    low = abs(modes) <= current_order
    coeff = np.fft.fft(current) / len(theta)
    a, b, delta = linear.min(), max(abs(quadratic)), max(abs(current))
    bound = (
        2 * delta / (a + np.sqrt(a * a - 4 * b * delta))
        if 4 * b * delta < a * a
        else np.inf
    )
    print(
        "radial-minimum normal current",
        dict(
            mean=float(current.mean()),
            peak=float(delta),
            linear_min=float(a),
            quadratic_max=float(b),
            implied_trace_bound=float(bound),
            actual_trace_peak=float(max(abs(value))),
            free_trace_rms=float(np.sqrt(np.mean(abs(value) ** 2))),
            zero_crossings=int(np.count_nonzero(signed * np.roll(signed, 1) < 0)),
            normal_flux_check=float(max(abs(direct - current))),
            controlled_order=current_order,
            low_max=float(2 * max(abs(coeff[1 : current_order + 1]))),
            high_tail_rms=float(np.linalg.norm(coeff[~low])),
            mode13_energy_fraction=float(
                2 * abs(coeff[13]) ** 2 / np.linalg.norm(coeff) ** 2
            ),
        ),
        flush=True,
    )


def plot_candidate(path, curves, wall, theta, signed, trace, far, change):
    """Show the physical geometry and the obstruction after the best radial shift."""
    import matplotlib.pyplot as plt

    angle = np.rad2deg(theta)
    ink, teal, orange = "#263d4c", "#007669", "#ab4e29"
    with plt.rc_context(
        {"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}
    ):
        fig = plt.figure(figsize=(10.1, 4.9), layout="constrained")
        grid_spec = fig.add_gridspec(2, 2, width_ratios=[1, 1.32])
        geometry = fig.add_subplot(grid_spec[:, 0], aspect="equal")
        for curve in curves:
            geometry.fill(curve.points.real, curve.points.imag, color=ink)
        geometry.fill(wall.real, wall.imag, color="#c4e4db", edgecolor=teal)
        geometry.text(0, 0, "added\nsolid", ha="center", va="center", color=ink)
        geometry.set(
            xlim=(-1.28, 1.28), ylim=(-1.28, 1.28), xlabel="$x_1$", ylabel="$x_2$"
        )
        geometry.set_title("Thirteen surrounding obstacles", fontsize=12, loc="left")
        signed_ax = fig.add_subplot(grid_spec[0, 1])
        signed_ax.axhline(0, color=ink, lw=0.6)
        power = int(np.floor(np.log10(max(abs(signed)))))
        signed_ax.plot(angle, signed / (10.0**power), lw=1.2, color=teal)
        signed_ax.set(
            ylabel="Signed field ($10^{" + str(power) + "}$)",
            xlabel="Angle around the insert (degrees)",
        )
        signed_ax.set_title(
            "Field left after moving the wall along each ray", fontsize=12, loc="left"
        )
        far_ax = fig.add_subplot(grid_spec[1, 1])
        scale = np.sqrt(np.mean(abs(far) ** 2))
        if np.linalg.norm(change) < 1e-13 * np.linalg.norm(far):
            wall_power = int(np.floor(np.log10(max(abs(trace)))))
            far_ax.plot(angle, abs(trace) / (10.0**wall_power), color=orange, lw=1.2)
            far_ax.set(
                ylabel="Magnitude ($10^{" + str(wall_power) + "}$)",
                xlabel="Angle around the insert (degrees)",
            )
            far_ax.set_title(
                "Original wave on the stored boundary", fontsize=12, loc="left"
            )
        else:
            far_ax.semilogy(
                angle, abs(far) / scale, lw=1.2, color=ink, label="Original field"
            )
            far_ax.semilogy(
                angle,
                abs(change) / scale,
                lw=1.2,
                color=orange,
                label="Change after insertion",
            )
            far_ax.set(
                ylabel="Relative magnitude", xlabel="Observation angle (degrees)"
            )
            far_ax.set_title("Scattered radiation at infinity", fontsize=12, loc="left")
            far_ax.legend(frameon=False, fontsize=8, loc="center left")
        for ax in [signed_ax, far_ax]:
            ax.set_xlim(0, 360)
            ax.set_xticks([0, 90, 180, 270, 360])
            ax.grid(axis="y", alpha=0.16)
        fig.savefig(path, bbox_inches="tight")
        plt.close(fig)


def check_wall_fits(path, nodes):
    from counterexample_crossing_mirrors import Graph
    from counterexample_steered_incidence import Graphs

    for record in json.loads(Path(path).read_text()):
        params = np.array(record["params"])
        n = record["degree"]
        mirror = record["label"].startswith("mirror")
        for count in nodes:
            t = grid(count, 0.38)
            if mirror:
                geometry = Graph(t, n, record["radius"])
                walls = [geometry.wall(params, flip=side)[0] for side in (1, -1)]
            else:
                geometry = Graphs(t, n)
                walls = [r * geometry.direction for r, _ in geometry.walls(params)]
            first, second = [Scattering([Boundary(wall)], 1, 0) for wall in walls]
            theta = grid(1600, 0.27)
            f, g = first.far(theta), second.far(theta)
            scale = (
                np.linalg.norm(f)
                if mirror
                else max(np.linalg.norm(f), np.linalg.norm(g))
            )
            print(
                record["label"],
                count,
                "relative far-field difference",
                np.linalg.norm(f - g) / scale,
                flush=True,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", nargs="?")
    parser.add_argument("--index", type=int, default=-1)
    parser.add_argument("--current-order", type=int, default=13)
    parser.add_argument(
        "--current",
        action="store_true",
        help="Check the mean-free normal current on the radially minimized graph",
    )
    parser.add_argument(
        "--figure", help="Plot the last mesh of the supplied thirteen-body geometry"
    )
    parser.add_argument("--nodes", nargs="+", type=int, default=[48, 72, 96, 128])
    parser.add_argument(
        "--wall-fits", help="JSON archive of crossing and nested endpoint fits"
    )
    args = parser.parse_args()
    print("circular partial-wave check, far and total", disk_check(), flush=True)
    if args.wall_fits:
        check_wall_fits(args.wall_fits, args.nodes)
    if args.record:
        data = json.loads(Path(args.record).read_text())
        record = data[args.index] if isinstance(data, list) else data
        for j, n in enumerate(args.nodes):
            print(
                comparison(
                    record,
                    n,
                    2 * n,
                    0.19 + 0.157 * j,
                    args.figure if j == len(args.nodes) - 1 else None,
                    args.current,
                    args.current_order,
                ),
                flush=True,
            )
