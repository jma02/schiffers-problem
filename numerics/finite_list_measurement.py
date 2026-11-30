"""Draw the one-wave measurement and the complex far field of the reference disk."""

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


def draw_measurement(ax, angle):
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set(xlim=(-3.05, 1.95), ylim=(-1.9, 1.95))
    teal = "#20576B"
    receiver_radius = 1.45  # The sensor ring and wavefronts are schematic.
    ax.add_patch(Circle((0, 0), receiver_radius, fill=False, ec=teal, lw=1.4))
    examples = np.radians([0, 30, 90, 120, 150, 180, 210, 240, 270, 300, 330])
    ax.scatter(
        receiver_radius * np.cos(examples),
        receiver_radius * np.sin(examples),
        marker="o",
        s=10,
        edgecolors=teal,
        facecolors="white",
        linewidths=0.7,
        zorder=3,
    )
    ax.text(0, -1.8, "Receivers in every direction", color=teal, ha="center")

    # Parallel phase fronts and a single arrow identify one incoming plane wave.
    for x in [-2.8, -2.49, -2.18, -1.87]:
        ax.plot([x, x], [-0.60, 0.60], color="#688A94", lw=0.85)
    ax.annotate(
        "",
        (-0.59, 0),
        (-2.85, 0),
        arrowprops=dict(arrowstyle="-|>", color="black", lw=1.2),
    )
    ax.text(
        -2.31, 0.88, "Incident\nplane wave", ha="center", va="bottom", linespacing=1.05
    )
    ax.text(-1.00, 0.10, r"$d$", ha="center")
    ax.add_patch(Circle((0, 0), 0.36, fc="#D2D4D4", ec="#45494A", lw=0.85, zorder=2))
    ax.text(0, 0, r"$D$", ha="center", va="center", zorder=3)
    direction = np.array([np.cos(angle), np.sin(angle)])
    receiver = receiver_radius * direction
    ax.annotate(
        "",
        receiver * 0.96,
        direction * 0.38,
        arrowprops=dict(arrowstyle="-|>", color="#994F28", lw=1.1),
    )
    ax.scatter(*receiver, s=24, color="#994F28", zorder=4)
    ax.text(*(receiver + [0.10, 0.10]), r"$r\theta_*$", color="#733A1B", va="bottom")
    ax.plot([0.40, 0.99], [0, 0], color="#838687", lw=0.6, ls=":")
    arc = np.linspace(0, angle, 80)
    ax.plot(0.61 * np.cos(arc), 0.61 * np.sin(arc), color="#53585B", lw=0.7)
    ax.text(0.84, 0.29, r"$60^\circ$", fontsize=8.0, ha="center", va="center")


def main():
    angle = np.pi / 3
    modes = np.arange(25)
    angles = np.linspace(0, 2 * np.pi, 721)
    pattern = far_field(modes, angles)
    marked = far_field(modes, np.array([angle]))[0]
    radii = np.array([10, 100, 1000])
    scaled = (
        np.sqrt(radii)
        * np.exp(-1j * radii)
        * scattered_field(modes, radii, np.array([angle]))[:, 0]
    )
    print("60-degree far field:", marked)
    for radius, value in zip(radii, scaled):
        print(f"r={radius}: scaled scattered field {value:.8f}")
    # Direct finite-range Hankel evaluation checks phase and normalization.
    assert np.all(np.diff(abs(scaled - marked)) < 0)
    assert abs(scaled[-1] - marked) < 8e-5
    assert np.max(abs(pattern - far_field(np.arange(37), angles))) < 1e-13

    plt.rcParams.update(
        {
            "font.family": "STIXGeneral",
            "mathtext.fontset": "stix",
            "font.size": 9.6,
            "pdf.fonttype": 42,
        }
    )
    fig = plt.figure(figsize=(6.35, 1.95))
    setup = fig.add_axes((0.005, 0.03, 0.485, 0.96))
    draw_measurement(setup, angle)
    graph = fig.add_axes((0.585, 0.235, 0.390, 0.685))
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
        ylabel="Far field",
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
        Path(__file__).with_suffix(".pdf"),
        metadata={"CreationDate": None, "ModDate": None},
    )
    plt.close(fig)


if __name__ == "__main__":
    main()
