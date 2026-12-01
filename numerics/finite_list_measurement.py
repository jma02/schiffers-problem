"""Draw the one-wave measurement and compare finite-range disk data with its far field."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np

from finite_list_disks import RADIUS, angular_basis, disk_coefficients, scattered_field
from finite_list_setup_field import setup_boundary, setup_pattern


def far_field(modes, angles):
    # The incident i^m cancels the order-dependent outgoing Hankel phase.
    factor = -np.sqrt(2 / np.pi) * np.exp(-0.25j * np.pi)
    return factor * (disk_coefficients(RADIUS, modes) @ angular_basis(modes, angles))


def corrected_readings(modes, radii, angle):
    values = scattered_field(modes, radii, np.array([angle]))[:, 0]
    return np.sqrt(radii) * np.exp(-1j * radii) * values


def draw_receiver_circle(geometry, angle, angle_prefix=r"\theta="):
    geometry.set(xlim=(-2.14, 1.27), ylim=(-1.32, 1.16))
    geometry.set_axis_off()
    teal, rust = "#20576B", "#994F28"
    for x in np.linspace(-2.03, -1.13, 5):
        geometry.plot([x, x], [-0.72, 0.72], color="#7798A4", lw=1)
    geometry.text(-1.59, 0.82, "Plane fronts", ha="center", fontsize=9.0)
    geometry.annotate("", xy=(-0.81, 0), xytext=(-2.08, 0),
                      arrowprops=dict(arrowstyle="-|>", color=teal, lw=1.6))
    geometry.text(-1.44, 0.08, r"$d$", ha="center", fontsize=12, color=teal,
                  bbox=dict(facecolor="white", edgecolor="none", pad=0.4))

    geometry.add_patch(Circle((0, 0), 1, fill=False, ec=teal, lw=1.25))
    geometry.text(0, -1.23, "Observation directions", ha="center", fontsize=9.0)
    phi = np.linspace(0, 2 * np.pi, 301)
    geometry.fill(*setup_boundary(phi), color="#343A3C", zorder=4)
    geometry.text(-0.025, 0, r"$D$", color="white", fontsize=12,
                  ha="center", va="center", zorder=5)
    geometry.plot([0, 1], [0, 0], lw=0.8, ls=":", color="#85898A")
    arc = np.linspace(0, angle, 70)
    geometry.plot(0.47 * np.cos(arc), 0.47 * np.sin(arc), lw=0.9, color=rust)
    geometry.plot([0, np.cos(angle)], [0, np.sin(angle)], color=rust, lw=1.45)
    geometry.plot(np.cos(angle), np.sin(angle), "o", ms=5.2, mec="white",
                  mew=0.75, mfc=rust, zorder=5)
    angle_label = rf"{angle_prefix}{np.rad2deg(angle):g}^\circ"
    geometry.text(0.47, 0.17, f"${angle_label}$", color=rust, fontsize=8.9,
                  ha="left", va="center")


def draw_full_aperture(angles, angle):
    fig = plt.figure(figsize=(6.35, 2.20))
    geometry = fig.add_axes((0.004, 0.159, 0.279, 0.681), aspect="equal")
    draw_receiver_circle(geometry, angle, angle_prefix="")
    examples = np.arange(12) * np.pi / 6
    geometry.scatter(np.cos(examples), np.sin(examples), s=9,
                     facecolor="white", edgecolor="#20576B", linewidth=0.7, zorder=3)

    graph = fig.add_axes((0.342, 0.244, 0.274, 0.52))
    degrees = np.rad2deg(angles)
    pattern = setup_pattern(angles)
    marked = setup_pattern(angle)
    theta = np.rad2deg(angle)
    teal, rust = "#20576B", "#994F28"
    graph.axhline(0, color="#9A9E9E", lw=0.6)
    graph.axvline(theta, color=rust, lw=0.85, ls=":")
    for values, value, style, color in [
        (pattern.real, marked.real, "-", teal),
        (pattern.imag, marked.imag, "--", rust),
    ]:
        graph.plot(degrees, values, style, color=color, lw=1.65)
        graph.plot(theta, value, "o", color=color, ms=5.2, mec="white", mew=0.65)
    graph.text(193, -0.39, "Real part", ha="center", color=teal, fontsize=8.6)
    graph.text(193, 0.295, "Imaginary part", ha="center", color=rust, fontsize=8.6)
    graph.set(xlim=(0, 360), ylim=(-0.95, 0.44), yticks=[-0.8, -0.4, 0, 0.4],
              xticks=[0, 60, 180, 270, 360], xlabel=r"Listening angle $\theta$ (degrees)")

    tone = fig.add_axes((0.703, 0.244, 0.281, 0.52))
    cycles = np.linspace(0, 1, 501)
    # In retarded cycles, the leading spread-corrected pressure is Re(F exp(-2πiτ)).
    clock = np.exp(-2j * np.pi * cycles)
    signal = (marked * clock).real
    peak_cycles = np.angle(marked) / (2 * np.pi) % 1
    sample_cycles = np.array([0.0, 0.25])
    samples = (marked * np.exp(-2j * np.pi * sample_cycles)).real
    assert np.allclose(samples, (marked.real, marked.imag), atol=1e-14, rtol=0)
    assert np.isclose((marked * np.exp(-2j * np.pi * peak_cycles)).real, abs(marked))
    tone.axhline(0, color="#9A9E9E", lw=0.6)
    tone.plot(cycles, clock.real, color="#626768", ls=(0, (3, 2)), lw=1.15)
    tone.plot(cycles, signal, color="#263B42", lw=1.8)
    tone.scatter(sample_cycles, samples, s=23, c=[teal, rust], edgecolors="white",
                 linewidths=0.65, zorder=4, clip_on=False)
    tone.text(0.5, -1.07, "Outgoing reference", color="#515657", ha="center",
              va="top", fontsize=8.3)
    tone.text(peak_cycles, abs(marked) + 0.10, "Scattered", color="#263B42",
              ha="center", fontsize=8.3)
    tone.set(xlim=(0, 1), ylim=(-1.41, 1.18), yticks=[-1, 0, 1],
             xlabel=r"Retarded time $t/T-kr/(2\pi)$")
    tone.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0", "¼", "½", "¾", "1"])
    for axis in (graph, tone):
        axis.spines[["top", "right"]].set_visible(False)
        axis.tick_params(length=2.6, labelsize=8.0, pad=2)
        axis.xaxis.label.set_size(8.8)
    for center, title in [(0.145, "One incoming plane wave"),
                          (0.477, "Far field by listening angle"),
                          (0.843, f"Scaled pressure at {theta:g}°")]:
        fig.text(center, 0.957, title, ha="center", va="top", fontsize=10.4)
    fig.text(0.843, 0.827, rf"Peak {abs(marked):.3f}, delay {peak_cycles:.3f}$\,T$",
             ha="center", va="center", fontsize=8.6)
    fig.savefig(Path(__file__).with_name("finite_list_directions.pdf"),
                metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def draw_setup_experiment(modes, angle, far_value):
    fig = plt.figure(figsize=(6.35, 2.36))
    geometry = fig.add_axes((0.012, 0.11, 0.417, 0.77), aspect="equal")
    draw_receiver_circle(geometry, angle)
    geometry.set_title("General obstacle (schematic)", fontsize=10.5, pad=5)
    teal, rust = "#20576B", "#994F28"
    pressure = fig.add_axes((0.535, 0.232, 0.450, 0.652))
    radii = np.linspace(RADIUS, 20, 1001)
    exact = scattered_field(modes, radii, np.array([angle]))[:, 0]
    prediction = np.exp(1j * radii) * far_value / np.sqrt(radii)
    # Check complex pressure, including the phase, across the plotted outer radii.
    outer = radii >= 10
    relative_error = np.max(np.abs(exact[outer] - prediction[outer]) / np.abs(prediction[outer]))
    assert relative_error < 0.01
    pressure.axhline(0, lw=0.6, color="#A5A8A8")
    pressure.plot(radii, exact.real, color=teal, lw=2, label="Exact disk solution")
    pressure.plot(radii, prediction.real, color=rust, lw=1.35,
                  ls=(0, (3.2, 2.3)), label="Far-field prediction")
    pressure.set(xlim=(0, 20.1), ylim=(-1.17, 0.52), xticks=[0, 5, 10, 15, 20],
                 yticks=[-1, -0.5, 0, 0.5], xlabel=r"Distance from disk center $r$",
                 ylabel=r"Scattered pressure at $t=0$")
    pressure.set_title(r"Disk scattering at $60^\circ$ ($a=0.45$, $k=1$)", fontsize=10.5, pad=5)
    pressure.spines[["top", "right"]].set_visible(False)
    pressure.tick_params(length=3, labelsize=8.7, pad=2)
    pressure.legend(loc="lower right", frameon=False, fontsize=8.8,
                    handlelength=2.5, labelspacing=0.32)
    fig.savefig(Path(__file__).with_name("finite_list_setup.pdf"),
                metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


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
    draw_full_aperture(angles, angle)
    draw_setup_experiment(modes, angle, marked)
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
