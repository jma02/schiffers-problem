"""Draw the one-wave measurement and compare finite-range disk data with its far field."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np

from finite_list_disks import RADIUS, angular_basis, disk_coefficients, scattered_field


def far_field(modes, angles):
    # The incident i^m cancels the order-dependent outgoing Hankel phase.
    factor = -np.sqrt(2 / np.pi) * np.exp(-0.25j * np.pi)
    return factor * (disk_coefficients(RADIUS, modes) @ angular_basis(modes, angles))


def corrected_readings(modes, radii, angle):
    values = scattered_field(modes, radii, np.array([angle]))[:, 0]
    return np.sqrt(radii) * np.exp(-1j * radii) * values


def draw_wave_maps(fig, modes, angle):
    # Both maps show the same square at source phase zero, in physical units.
    incident = fig.add_axes((0.005, 0.18, 0.242, 0.71), aspect="equal")
    scattered = fig.add_axes((0.262, 0.18, 0.242, 0.71), aspect="equal")
    extent = 12
    samples = np.linspace(-extent, extent, 420)
    pressure_style = dict(cmap="RdBu_r", vmin=-1, vmax=1)
    incident.imshow(np.broadcast_to(np.cos(samples), (samples.size, samples.size)),
                    extent=(-extent, extent, -extent, extent), origin="lower",
                    **pressure_style)
    incident.annotate(r"$d$", xy=(6.5, 0), xytext=(-6.5, 0), va="center",
                      color="black", bbox=dict(fc="white", ec="none", pad=1.5),
                      arrowprops=dict(arrowstyle="-|>", lw=1.5, color="black"))

    r_edges = np.linspace(RADIUS, np.sqrt(2) * extent, 280)
    phi_edges = np.linspace(0, 2 * np.pi, 481)
    r_mid = (r_edges[:-1] + r_edges[1:]) / 2
    phi_mid = (phi_edges[:-1] + phi_edges[1:]) / 2
    wave = scattered_field(modes, r_mid, phi_mid)
    mesh = scattered.pcolormesh(np.outer(r_edges, np.cos(phi_edges)),
                                np.outer(r_edges, np.sin(phi_edges)), wave.real,
                                shading="flat", rasterized=True, **pressure_style)
    scattered.add_patch(Circle((0, 0), RADIUS, fc="#282828", ec="black", lw=0.4))
    ring = 10
    scattered.add_patch(Circle((0, 0), ring, fill=False, ec="#244a54", lw=1.1))
    examples = np.radians(np.arange(0, 360, 30))
    scattered.scatter(ring * np.cos(examples), ring * np.sin(examples),
                      s=6, fc="white", ec="#244a54", lw=0.55)
    x, y = ring * np.cos(angle), ring * np.sin(angle)
    scattered.plot([0, x], [0, y], color="#71300f", lw=0.95)
    scattered.plot(x, y, marker="o", ms=4.4, mfc="#994F28", mec="white", mew=0.5)
    scattered.annotate(r"$60^\circ$", (x, y), (4, 0), textcoords="offset points",
                       color="#59280E", ha="left", va="center", fontsize=8.2,
                       bbox=dict(fc="white", ec="none", pad=0.6))
    for axis, title in [(incident, "Incident plane wave"), (scattered, "Scattered wave")]:
        axis.set(xlim=(-extent, extent), ylim=(-extent, extent), xticks=[], yticks=[])
        axis.set_title(title, fontsize=10, pad=3)
        for spine in axis.spines.values():
            spine.set_visible(False)

    scale = fig.colorbar(mesh, cax=fig.add_axes((0.131, 0.120, 0.24, 0.032)),
                         ticks=[-1, 0, 1], orientation="horizontal")
    scale.ax.tick_params(labelsize=7.8, length=2, pad=1)
    scale.ax.set_xlabel("Pressure at source phase zero", fontsize=8.2, labelpad=0)


def draw_range_experiment(modes, angle, far_value):
    fig = plt.figure(figsize=(6.35, 2.38))
    field = fig.add_axes((0.067, 0.27, 0.220, 0.61), aspect="equal")
    radial_edges = np.linspace(RADIUS, 16, 257)
    angle_edges = np.linspace(0, 2 * np.pi, 481)
    radial_centers = (radial_edges[:-1] + radial_edges[1:]) / 2
    angle_centers = (angle_edges[:-1] + angle_edges[1:]) / 2
    incident = np.exp(1j * np.outer(radial_centers, np.cos(angle_centers)))
    pressure = (incident + scattered_field(modes, radial_centers, angle_centers)).real
    mesh = field.pcolormesh(
        np.outer(radial_edges, np.cos(angle_edges)),
        np.outer(radial_edges, np.sin(angle_edges)),
        pressure, shading="flat", cmap="RdBu_r", vmin=-1.5, vmax=1.5, rasterized=True,
    )
    field.add_patch(Circle((0, 0), RADIUS, fc="#565656", ec="black", lw=0.55))
    field.add_patch(Circle((0, 0), 10, fill=False, ec="#414141", lw=0.65, ls=":"))
    x, y = 10 * np.cos(angle), 10 * np.sin(angle)
    field.plot([0, x], [0, y], color="black", lw=0.8)
    field.plot(x, y, marker="o", ms=4, markerfacecolor="white", markeredgecolor="black")
    field.set(xlim=(-11, 11), ylim=(-11, 11), xticks=[-10, 0, 10],
              yticks=[-10, 0, 10], ylabel=r"$x_2$", xlabel=r"$x_1$")
    field.yaxis.labelpad = 0
    color_axis = fig.add_axes((0.092, 0.060, 0.17, 0.031))
    fig.colorbar(mesh, cax=color_axis, ticks=[-1.5, 0, 1.5], orientation="horizontal")
    field.set_title(r"Total pressure $\mathrm{Re}\,U_a$", fontsize=9.1)

    trace = fig.add_axes((0.358, 0.27, 0.244, 0.61))
    total = np.exp(1j * 10 * np.cos(angle)) + scattered_field(
        modes, np.array([10.0]), np.array([angle])
    )[0, 0]
    cycles = np.linspace(0, 1, 401)
    pressure = (total * np.exp(-2j * np.pi * cycles)).real
    trace.axhline(0, color="#9b9e9f", lw=0.55)
    trace.plot(cycles, pressure, color="#20576B", lw=1.65)
    sample_cycles = np.array([0, 0.25])
    samples = (total * np.exp(-2j * np.pi * sample_cycles)).real
    assert np.allclose(samples, [total.real, total.imag], atol=1e-14, rtol=0)
    trace.scatter(sample_cycles, samples, s=21, color="#994F28", zorder=3)
    for x_sample, reading, label, offset in zip(
        sample_cycles, samples, (r"$\mathrm{Re}\,U$", r"$\mathrm{Im}\,U$"),
        ((4, 5), (2, -12)),
    ):
        trace.annotate(label, (x_sample, reading), xytext=offset,
                       textcoords="offset points", color="#733A1B", fontsize=8.3)
    trace.set(xlim=(-0.045, 1.02), ylim=(-1.30, 1.20), yticks=[-1, 0, 1],
              xlabel="Time (periods)")
    trace.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0", "¼", "½", "¾", "1"])
    trace.set_title("One receiver, one period", fontsize=9.1)

    corrected = fig.add_axes((0.709, 0.27, 0.269, 0.61))
    distances = np.geomspace(1, 1000, 251)
    path = corrected_readings(modes, distances, angle)
    corrected.plot(path.real, path.imag, color="#20576B", lw=1.5)
    markers = np.array([1, 3, 10])
    points = corrected_readings(modes, markers, angle)
    corrected.scatter(points.real, points.imag, s=16, color="#20576B", zorder=3)
    for radius, point, offset in zip(markers, points, [(-9, 5), (-13, 7), (5, -1)]):
        corrected.annotate(f"$r={radius}$", (point.real, point.imag), xytext=offset,
                           textcoords="offset points", fontsize=8.1)
    corrected.scatter(far_value.real, far_value.imag, marker="*", s=58,
                      color="#994F28", zorder=4)
    corrected.annotate(r"$F_D(60^\circ)$", (far_value.real, far_value.imag),
                       xytext=(6, -3), textcoords="offset points", fontsize=8.2,
                       color="#733A1B")
    corrected.set(xlim=(-0.762, -0.693), ylim=(0.128, 0.165),
                  xticks=[-0.75, -0.73, -0.71], yticks=[0.13, 0.14, 0.15, 0.16],
                  xlabel="Real part", ylabel="Imaginary part")
    corrected.set_title("After range correction", fontsize=9.1)
    for axis in (trace, corrected):
        axis.spines[["top", "right"]].set_visible(False)
    for axis in (trace, field, corrected, color_axis):
        axis.tick_params(length=2.0, labelsize=7.7, pad=2)
    fig.savefig(Path(__file__).with_name("finite_list_range.pdf"), dpi=240,
                metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def main():
    angle = np.pi / 3
    modes = np.arange(25)
    angles = np.linspace(0, 2 * np.pi, 721)
    pattern = far_field(modes, angles)
    marked = far_field(modes, np.array([angle]))[0]
    radii = np.array([10, 100, 1000])
    scaled = corrected_readings(modes, radii, angle)
    print("60-degree far field:", marked)
    incident_at_ten = np.exp(1j * radii[0] * np.cos(angle))
    total_at_ten = incident_at_ten + scattered_field(modes, radii[:1], np.array([angle]))[0, 0]
    print(f"r=10: total {total_at_ten:.8f}, incident {incident_at_ten:.8f}")
    for radius, value in zip(radii, scaled):
        print(f"r={radius}: scaled scattered field {value:.8f}")
    # Direct finite-range Hankel evaluation checks phase and normalization.
    assert np.all(np.diff(abs(scaled - marked)) < 0)
    assert abs(scaled[-1] - marked) < 8e-5
    assert np.max(abs(pattern - far_field(np.arange(37), angles))) < 1e-13
    wall_angles = np.linspace(0, 2 * np.pi, 361)
    wall_trace = scattered_field(modes, np.array([RADIUS]), wall_angles)[0]
    assert np.max(abs(wall_trace + np.exp(1j * RADIUS * np.cos(wall_angles)))) < 1e-13

    plt.rcParams.update(
        {
            "font.family": "STIXGeneral",
            "mathtext.fontset": "stix",
            "font.size": 9.6,
            "pdf.fonttype": 42,
        }
    )
    fig = plt.figure(figsize=(6.35, 2.20))
    draw_wave_maps(fig, modes, angle)
    graph = fig.add_axes((0.590, 0.238, 0.390, 0.615))
    graph.set_title("Complex far-field pattern", fontsize=10, pad=4)
    degrees = np.degrees(angles)
    teal, rust = "#20576B", "#994F28"
    graph.axhline(0, color="#9b9e9f", lw=0.55)
    graph.axvline(60, color="#85898a", lw=0.8, ls=":")
    graph.plot(degrees, pattern.real, color=teal, lw=1.65, label=r"$\mathrm{Re}\,F_D$")
    graph.plot(
        degrees, pattern.imag, color=rust, lw=1.65, ls="--", label=r"$\mathrm{Im}\,F_D$"
    )
    graph.scatter([60, 60], [marked.real, marked.imag], s=16, c=[teal, rust], zorder=4)
    graph.set(
        xlim=(0, 360),
        ylim=(-1, 0.59),
        xticks=[0, 90, 180, 270, 360],
        yticks=[-1, -0.5, 0, 0.5],
        xlabel="Observation angle (degrees)",
        ylabel="Far-field value",
    )
    graph.spines[["top", "right"]].set_visible(False)
    graph.tick_params(length=3)
    graph.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 0.45),
        ncol=2,
        fontsize=8.3,
        frameon=False,
        handlelength=1.5,
        columnspacing=1.0,
    )
    fig.savefig(
        Path(__file__).with_suffix(".pdf"), dpi=240,
        metadata={"CreationDate": None, "ModDate": None},
    )
    plt.close(fig)
    draw_range_experiment(modes, angle, marked)


if __name__ == "__main__":
    main()
