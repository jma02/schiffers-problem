"""Planar sound-soft scattering by the opening figure's obstacle at k=1."""

from functools import cache
from pathlib import Path

import numpy as np
from scipy.linalg import lstsq
from scipy.spatial.distance import cdist
from scipy.special import hankel1, jv


def setup_boundary(angles):
    """Return (x, y) on the obstacle wall at the given parameters in radians."""
    angles = np.asarray(angles)
    radius = 0.38 * (1 + 0.20 * np.cos(3 * angles + 0.3) + 0.12 * np.sin(2 * angles))
    return radius * np.cos(angles), 0.86 * radius * np.sin(angles)


def _angles(count, shift):
    return 2 * np.pi * (np.arange(count) + shift) / count


def _green(receivers, sources):
    return 0.25j * hankel1(0, cdist(receivers, sources))


def _solve(boundary, count, scale, source_shift, wall_shift):
    # Radial contraction of this star-shaped wall puts every source in the solid.
    sources = scale * np.column_stack(boundary(_angles(count, source_shift)))
    wall = np.column_stack(boundary(_angles(2 * count, wall_shift)))
    weights = lstsq(_green(wall, sources), -np.exp(1j * wall[:, 0]), cond=1e-13)[0]
    return sources, weights


@cache
def _setup_solution():
    return _solve(setup_boundary, 200, 0.82, 0.05, 0.12)


def _far_field(angles, sources, weights):
    directions = np.stack((np.cos(angles), np.sin(angles)), axis=-1)
    # Leading coefficient of (i/4) H_0^(1)(|r theta - source|).
    factor = np.exp(0.25j * np.pi) / np.sqrt(8 * np.pi)
    return factor * (np.exp(-1j * (directions @ sources.T)) @ weights)


def setup_pattern(angles):
    """Return F(theta) for incident exp(i*x) and the supplied angles in radians."""
    return _far_field(angles, *_setup_solution())


def _wall_residual(boundary, sources, weights):
    wall = np.column_stack(boundary(_angles(997, 0.537)))
    return np.max(np.abs(np.exp(1j * wall[:, 0]) + _green(wall, sources) @ weights))


def ring_experiment(angles, reference):
    """Convert complex pressure samples on one enclosing circle to the far field."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle

    radius = 2.0
    sources, weights = _setup_solution()
    counts = [5, 9, 17, 33]
    errors = []
    for count in counts:
        theta = _angles(count, 0)
        sensors = radius * np.column_stack((np.cos(theta), np.sin(theta)))
        incident = np.exp(1j * sensors[:, 0])
        total = incident + _green(sensors, sources) @ weights
        # Odd sensor counts give one unambiguous symmetric band of Fourier orders.
        orders = np.arange(-(count // 2), count // 2 + 1)
        trace_modes = np.fft.fftshift(np.fft.fft(total - incident)) / count
        order = np.abs(orders)
        outgoing = trace_modes / hankel1(order, radius)
        far_modes = np.sqrt(2 / np.pi) * np.exp(-1j * np.pi * (order / 2 + 0.25)) * outgoing
        recovered = np.exp(1j * np.outer(angles, orders)) @ far_modes
        errors.append(np.max(np.abs(recovered - reference)))
        print(f"{count:2d} receivers at r=2: maximum complex far-field error {errors[-1]:.4e}")
        if count == 9:
            display_sensors = sensors
            display_angles, display_total, display_recovered = theta, total, recovered

    assert np.all(np.diff(errors) < 0) and errors[-1] < 1e-10
    teal, rust = "#20576B", "#994F28"
    with plt.rc_context({"font.family": "STIXGeneral", "mathtext.fontset": "stix",
                         "font.size": 9, "axes.titlesize": 10.5, "pdf.fonttype": 42}):
        fig, (geometry, raw, far) = plt.subplots(
            1, 3, figsize=(6.35, 2.18), width_ratios=(0.84, 1.06, 1.14),
            layout="constrained")
        geometry.set(title="Microphone positions", aspect="equal",
                     anchor="N", xlim=(-2.22, 2.55), ylim=(-2.75, 2.26))
        geometry.set_axis_off()
        geometry.add_patch(Circle((0, 0), radius, fill=False, ec=teal, lw=0.9))
        radius_end = display_sensors[1]
        geometry.plot([0, radius_end[0]], [0, radius_end[1]], color=teal, lw=0.7)
        geometry.text(0.63, 1.06, r"$r=2$", ha="center", va="center")
        geometry.fill(*setup_boundary(_angles(360, 0)), color="#343A3C", zorder=3)
        geometry.scatter(*display_sensors.T, color=teal, s=15, zorder=4)
        geometry.text(2.14, 0, r"$0^\circ$", ha="left", va="center", fontsize=8)
        geometry.text(-1.95, -2.5, "Incident plane", ha="left", va="center")
        geometry.annotate("", xy=(1.91, -2.5), xytext=(0.66, -2.5),
                          arrowprops=dict(arrowstyle="-|>", color=rust, lw=1.3))
        raw.plot(np.rad2deg(display_angles), display_total.real, "o", ms=4,
                 color=teal, label=r"$t=0$")
        raw.plot(np.rad2deg(display_angles), display_total.imag, "s", ms=3.8,
                 mfc="none", color=rust, label=r"$t=T/4$")
        raw.set(title="Nine pressure readings", ylabel="Total pressure", ylim=(-1.5, 1.5))
        raw.legend(loc="upper center", ncol=2, frameon=False, handletextpad=0.2,
                   columnspacing=1.0, borderaxespad=0.12)
        for values, color, style, name in [(reference.real, teal, "-", "Real"),
                                           (reference.imag, rust, "--", "Imaginary")]:
            far.plot(np.rad2deg(angles), values, color=color, ls=style, label=name)
        marks = np.arange(0, len(angles) - 1, 48)
        for values in (display_recovered.real, display_recovered.imag):
            far.scatter(np.rad2deg(angles[marks]), values[marks], s=15,
                        facecolors="none", edgecolors="black", linewidths=0.6, zorder=3)
        far.set(title="Recovered far field", ylabel="Far-field value",
                ylim=(-1.1, 0.45))
        far.legend(loc="center right", frameon=False, handlelength=1.6)
        for axis in (raw, far):
            axis.set(xlim=(-7, 365), xticks=[0, 90, 180, 270, 360],
                     xlabel="Listening angle (degrees)")
            axis.spines[["top", "right"]].set_visible(False)
        fig.savefig(Path(__file__).with_name("finite_list_ring.pdf"),
                    metadata={"CreationDate": None, "ModDate": None})
        plt.close(fig)


def compare_receiver_radii(angles, reference):
    """Show the far-field limit at every listening angle for the same source."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sources, weights = _setup_solution()
    unit_directions = np.column_stack((np.cos(angles), np.sin(angles)))
    degrees = np.rad2deg(angles)
    radii = (1, 4, 16)
    with plt.rc_context({"font.family": "STIXGeneral", "mathtext.fontset": "stix",
                         "font.size": 9, "axes.titlesize": 10, "pdf.fonttype": 42}):
        fig, axes = plt.subplots(1, 3, figsize=(6.35, 2.0))
        fig.subplots_adjust(left=0.08, right=0.97, top=0.86, bottom=0.32, wspace=0.34)
        styles = [("#9c4929", "--"), ("#35758b", "-."), ("#424659", ":")]
        errors = []
        for radius, (color, dash) in zip(radii, styles):
            scattered = _green(radius * unit_directions, sources) @ weights
            corrected = np.sqrt(radius) * np.exp(-1j * radius) * scattered
            errors.append(np.max(np.abs(corrected - reference)))
            components = (scattered.real, corrected.real, corrected.imag)
            for axis, values in zip(axes, components):
                axis.plot(degrees, values, color=color, ls=dash, lw=1.45,
                          label=f"$r={radius}$")
        # Mark the independently calculated limiting coefficient at sparse angles.
        for axis, values in zip(axes[1:], (reference.real, reference.imag)):
            axis.plot(degrees[::60], values[::60], ls="none", marker="o", ms=3.4,
                      mfc="white", mec="#181818", mew=0.8, label="Far-field limit")
        for axis, title in zip(axes, ("Raw scattered pressure",
                                      "Corrected real part", "Corrected imaginary part")):
            axis.set(title=title, xlim=(-5, 365), xticks=(0, 180, 360))
            axis.spines[["top", "right"]].set_visible(False)
            axis.tick_params(length=3)
        axes[1].set_xlabel("Listening angle (degrees)", labelpad=1)
        handles, labels = axes[-1].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False,
                   handlelength=1.8, columnspacing=1.5)
        fig.savefig(Path(__file__).with_name("finite_list_receiver_radii.pdf"),
                    metadata={"CreationDate": None, "ModDate": None})
        plt.close(fig)
    for radius, error in zip(radii, errors):
        print(f"r={radius}: maximum complex range-correction error {error:.6f}")
    assert np.all(np.diff(errors) < 0) and errors[-1] < 0.009


def main():
    angles = np.linspace(0, 2 * np.pi, 721)
    solution = _setup_solution()
    pattern = setup_pattern(angles)
    coarse = _solve(setup_boundary, 120, 0.78, 0.4, 0.31)
    coarse_residual = _wall_residual(setup_boundary, *coarse)
    fine_residual = _wall_residual(setup_boundary, *solution)
    refinement = np.max(np.abs(pattern - _far_field(angles, *coarse)))
    print(f"Maximum wall residual, 120 and 200 sources: {coarse_residual:.3e}, {fine_residual:.3e}")
    print(f"Maximum far-field change over 721 angles: {refinement:.3e}")
    assert fine_residual < coarse_residual < 1e-6 and fine_residual < 1e-9
    assert refinement < 1e-10

    angle = np.pi / 3
    marked = setup_pattern(angle)
    print(f"F(60 degrees) = {marked:.12f}, magnitude {abs(marked):.9f}, phase {np.angle(marked, deg=True):.6f} degrees")
    radii = np.array([10., 100., 1000.])
    receivers = np.outer(radii, [np.cos(angle), np.sin(angle)])
    sources, weights = solution
    scaled = np.sqrt(radii) * np.exp(-1j * radii) * (_green(receivers, sources) @ weights)
    errors = np.abs(scaled - marked)
    for radius, reading, error in zip(radii, scaled, errors):
        print(f"r={radius:g}, corrected reading {reading:.9f}, absolute error {error:.3e}")
    assert np.all(errors[1:] < 0.12 * errors[:-1]) and errors[-1] < 2e-4

    # Check the sign, angular dependence and normalization against the exact disk series.
    def disk_boundary(phi):
        return 0.45 * np.cos(phi), 0.45 * np.sin(phi)

    disk = _solve(disk_boundary, 96, 0.72, 0.28, 0.19)
    modes = np.arange(25)
    coefficients = np.where(modes == 0, 1, 2) * jv(modes, 0.45) / hankel1(modes, 0.45)
    disk_exact = (-np.sqrt(2 / np.pi) * np.exp(-0.25j * np.pi)
                  * (coefficients @ np.cos(np.outer(modes, angles))))
    disk_error = np.max(np.abs(_far_field(angles, *disk) - disk_exact))
    print(f"Maximum error against the analytic disk pattern: {disk_error:.3e}")
    assert disk_error < 1e-11
    ring_experiment(angles, pattern)
    compare_receiver_radii(angles, pattern)


if __name__ == "__main__":
    main()
