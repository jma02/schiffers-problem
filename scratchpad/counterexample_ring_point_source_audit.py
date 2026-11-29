"""Independent point-source collocation check of the 1% corrugated insertion.

Use OPENBLAS_NUM_THREADS=1 python scratchpad/counterexample_ring_point_source_audit.py .
This solver evaluates point-source kernels directly. It does not use Graf
translations or the ring multipole solver. Each geometry is solved separately.
"""

import numpy as np
from scipy.linalg import lstsq
from scipy.optimize import minimize_scalar
from scipy.special import hankel1, jn_zeros


COUNT = 15
TAU = 2 * np.pi
ROTATIONS = np.exp(1j * TAU * np.arange(COUNT) / COUNT)
INCIDENCE = 0.38 * np.pi / COUNT
WAVENUMBER = 11.8105891266834
DISK_RADIUS = 0.8 * np.sin(np.pi / COUNT)
INSERT_RADIUS = jn_zeros(1, 1)[0] / WAVENUMBER
MEAN_CHANGE = -0.00069484176068195


def angles(count, offset):
    return TAU * (np.arange(count) + offset) / count


def insert_points(theta):
    radius = INSERT_RADIUS * (1 + MEAN_CHANGE + 0.01 * np.cos(COUNT * theta))
    return radius * np.exp(1j * theta)


def incident(points):
    return np.exp(1j * WAVENUMBER * np.real(points * np.exp(-1j * INCIDENCE)))


def kernel(targets, sources):
    return hankel1(0, WAVENUMBER * np.abs(targets[:, None] - sources[None, :]))


def solve(disk_count, disk_fraction, insert_count=0, insert_fraction=None):
    """Build one representative from every rotational orbit of nodes or sources."""
    nodes = 1 + DISK_RADIUS * np.exp(1j * angles(2 * disk_count, 0.29))
    sources = 1 + DISK_RADIUS * disk_fraction * np.exp(1j * angles(disk_count, 0.73))
    if insert_count:
        insert_nodes = insert_points(angles(3 * insert_count, 0.39) / COUNT)
        insert_sources = insert_fraction * INSERT_RADIUS * np.exp(
            1j * angles(insert_count, 0.61) / COUNT
        )
        nodes = np.r_[nodes, insert_nodes]
        sources = np.r_[sources, insert_sources]

    blocks = np.array([kernel(nodes, rotation * sources) for rotation in ROTATIONS])
    systems = COUNT * np.fft.ifft(blocks, axis=0)
    loads = np.fft.fft(-incident(ROTATIONS[:, None] * nodes), axis=0) / COUNT
    modes = np.array(
        [
            lstsq(matrix, rhs, cond=3e-14, lapack_driver="gelsd")[0]
            for matrix, rhs in zip(systems, loads)
        ]
    )
    return (ROTATIONS[:, None] * sources).ravel(), (COUNT * np.fft.ifft(modes, axis=0)).ravel()


def total(solution, targets):
    sources, coefficients = solution
    targets = np.atleast_1d(targets)
    batches = np.array_split(targets, max(1, len(targets) // 50))
    scattered = np.concatenate([kernel(batch, sources) @ coefficients for batch in batches])
    return incident(targets) + scattered


def far_field(solution):
    sources, coefficients = solution
    batches = np.array_split(angles(3072, 0.37), 32)
    amplitudes = []
    for batch in batches:
        projection = np.real(np.exp(-1j * batch[:, None]) * sources)
        amplitudes.append(np.exp(-1j * WAVENUMBER * projection) @ coefficients)
    return np.concatenate(amplitudes)


def check(disk_count, disk_fraction, insert_count, insert_fraction, figure_path=None):
    native = solve(disk_count, disk_fraction)
    augmented = solve(disk_count, disk_fraction, insert_count, insert_fraction)
    theta = angles(1201, 0.7)
    candidate = insert_points(theta)
    disk_tests = (
        ROTATIONS[:, None] * (1 + DISK_RADIUS * np.exp(1j * angles(77, 0.79)))
    ).ravel()
    trace = total(native, candidate)
    peak_angle = theta[np.argmax(abs(trace))]
    step = TAU / len(theta)
    maximum = minimize_scalar(
        lambda t: -abs(total(native, insert_points(t))[0]),
        bounds=(peak_angle - step, peak_angle + step),
        method="bounded",
    )
    base_far = far_field(native)
    far_difference = far_field(augmented) - base_far
    relative_difference = np.linalg.norm(far_difference) / np.linalg.norm(base_far)
    print(f"{disk_count} sources/disk, {COUNT * insert_count} insert sources")
    print(f"native insert maximum {(-maximum.fun):.10g}, angular RMS {np.mean(abs(trace)**2)**0.5:.10g}")
    print(f"relative far-field L2 difference {relative_difference:.8g}")
    print(f"native original disk max residual {np.max(abs(total(native, disk_tests))):.5g}")
    print(f"augmented insert max residual {np.max(abs(total(augmented, candidate))):.5g}")
    print(f"augmented original disk max residual {np.max(abs(total(augmented, disk_tests))):.5g}")
    if figure_path:
        plot_check(figure_path, theta, candidate, trace, base_far, far_difference)


def plot_check(path, theta, wall, trace, base_far, far_difference):
    """Plot the two tests using values from the same independent forward solves."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle
    from matplotlib.ticker import MultipleLocator

    ink, teal, rust = "#253c49", "#087b72", "#a64927"
    with plt.rc_context({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False}):
        fig = plt.figure(figsize=(9.4, 4.7), layout="constrained")
        layout = fig.add_gridspec(2, 2, width_ratios=[1, 1.25])
        geometry = fig.add_subplot(layout[:, 0], aspect="equal")
        for center in ROTATIONS:
            geometry.add_patch(Circle((center.real, center.imag), DISK_RADIUS, color=ink))
        geometry.fill(wall.real, wall.imag, color="#cde8df", edgecolor=teal)
        geometry.text(0, 0, "added\nsolid", ha="center", va="center", color=ink)
        geometry.set(xlim=(-1.25, 1.25), ylim=(-1.25, 1.25), xlabel="$x_1$", ylabel="$x_2$")
        geometry.set_title("Fifteen disks and a central insert", loc="left", fontsize=12)

        boundary = fig.add_subplot(layout[0, 1])
        boundary.plot(np.rad2deg(theta), abs(trace), lw=1.1, color=teal)
        boundary.set(ylabel="Field magnitude", ylim=(0, 150))
        boundary.set_title("Original wave on the proposed boundary", loc="left", fontsize=12)
        boundary.set_xlabel("Angle around the insert (degrees)")

        far = fig.add_subplot(layout[1, 1])
        receiver = np.rad2deg(angles(len(base_far), 0.37))
        scale = np.sqrt(np.mean(abs(base_far)**2))
        far.semilogy(receiver, abs(base_far)/scale, color=ink, lw=1.2, label="Original far field")
        far.semilogy(receiver, abs(far_difference)/scale, color=rust, lw=1.2,
                     label="Change after insertion")
        far.set(ylabel="Relative magnitude", xlabel="Observation angle (degrees)")
        far.set_title("Radiation measured at infinity", loc="left", fontsize=12)
        far.legend(frameon=False, fontsize=8, loc="center left")
        for panel in (boundary, far):
            panel.set_xlim(0, 360)
            panel.xaxis.set_major_locator(MultipleLocator(90))
            panel.grid(axis="y", alpha=0.16)
        fig.savefig(path, bbox_inches="tight")
        plt.close(fig)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure", help="Save the fine-grid comparison plot to this path")
    args = parser.parse_args()
    check(104, 0.71, 34, 0.90)
    check(116, 0.70, 36, 0.91, args.figure)
