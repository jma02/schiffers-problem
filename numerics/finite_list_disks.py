"""Reproduce the disk experiments in finite_list_short.tex at k=1."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq
from scipy.special import hankel1, jn_zeros, jv, yv

RADIUS = 9 / 20
ENCLOSURE = 3.0
OUTPUT = Path(__file__).with_suffix(".pdf")


def disk_coefficients(radius, modes):
    return jv(modes, radius) / hankel1(modes, radius)


def angular_basis(modes, angles):
    # Combine the +m and -m terms of the plane-wave solution.
    return np.where(modes == 0, 1, 2)[:, None] * np.cos(np.outer(modes, angles))


def scattered_field(modes, radii, angles):
    radial = hankel1(modes[None, :], radii[:, None])
    return -(radial * (1j**modes * disk_coefficients(RADIUS, modes))) @ angular_basis(
        modes, angles
    )


def resonant_radius():
    def determinant(r):
        return jv(1, r) * yv(1, RADIUS) - yv(1, r) * jv(1, RADIUS)

    return brentq(determinant, 3.8, 4.2, xtol=1e-14)


def exterior_bound(r):
    return np.sqrt(2 / (np.pi * r)) + 2 * np.expm1(RADIUS / 2)


def rms(values):
    return np.sqrt(np.mean(np.abs(values) ** 2))


def check_measurements(b):
    angles = 2 * np.pi * (np.arange(2048) + 0.37) / 2048
    print("mode cutoff   wall RMS (Parseval)   relative far-field RMS")
    for cutoff in (8, 12, 24, 36):
        modes = np.arange(cutoff + 1)
        weights = np.where(modes == 0, 1, 2)
        ca = disk_coefficients(RADIUS, modes)
        cb = disk_coefficients(b, modes)
        trace = jv(modes, b) - ca * hankel1(modes, b)
        trace_rms = np.linalg.norm(np.sqrt(weights) * trace)
        relative = np.linalg.norm(np.sqrt(weights) * (cb - ca)) / np.linalg.norm(
            np.sqrt(weights) * ca
        )
        print(f"{cutoff:11d}   {trace_rms:19.12f}   {relative:22.12f}")
        if cutoff == 36:
            wall_values = (
                np.exp(1j * b * np.cos(angles))
                + scattered_field(modes, np.array([b]), angles)[0]
            )
            basis = angular_basis(modes, angles)
            assert abs(rms(wall_values) - trace_rms) < 1e-12
            assert abs(rms((cb - ca) @ basis) / rms(ca @ basis) - relative) < 1e-12
            assert abs(cb[1] - ca[1]) < 1e-13 and abs(ca[1]) > 0.1
            print(f"dipole outgoing coefficient {-ca[1]:.10f}")


def make_figure(b):
    modes = np.arange(25)
    angles = np.linspace(0, np.pi, 1025)
    radii = np.linspace(RADIUS, 4.25, 245)
    maximum = np.max(abs(scattered_field(modes, radii, angles)), axis=1)
    trace = (
        np.exp(1j * b * np.cos(angles))
        + scattered_field(modes, np.array([b]), angles)[0]
    )
    teal, rust, gray = "#20576B", "#994F28", "#53585B"
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "font.size": 8.2, "pdf.fonttype": 42}
    )
    fig, (exterior, wall) = plt.subplots(1, 2, figsize=(6.3, 2.2))
    fig.subplots_adjust(left=0.092, right=0.985, bottom=0.23, top=0.96, wspace=0.33)
    exterior.plot(
        radii, exterior_bound(radii), color=rust, lw=1.6, label="Analytic upper bound"
    )
    exterior.plot(radii, maximum, color=teal, lw=1.6, label="Sampled maximum")
    exterior.axhline(1, color=gray, lw=0.85, ls=":", zorder=0)
    exterior.scatter(ENCLOSURE, exterior_bound(ENCLOSURE), color=rust, s=17, zorder=3)
    exterior.set(
        xlim=(RADIUS, radii[-1]),
        ylim=(0, 1.85),
        xlabel="Radius  $r$",
        ylabel=r"Scattered amplitude  $|w_a|$",
        xticks=[1, 2, 3, 4],
    )
    exterior.legend(frameon=False, loc="upper right", fontsize=7.4)
    wall.plot(np.degrees(angles), abs(trace), color=teal, lw=1.7, label="Plane wave")
    wall.axhline(0, color=rust, lw=1.5, ls="--", label="Cylindrical dipole")
    wall.set(
        xlim=(0, 180),
        xticks=[0, 45, 90, 135, 180],
        ylim=(-0.10, 1.75),
        xlabel=r"Angle on outer circle  $\theta$ (degrees)",
        ylabel=r"Total amplitude  $|U_a(b,\theta)|$",
    )
    wall.legend(frameon=False, loc="upper left", fontsize=7.4)
    for axis in (exterior, wall):
        axis.spines[["top", "right"]].set_visible(False)
        axis.tick_params(length=3)
    fig.savefig(OUTPUT, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    b = resonant_radius()
    v = np.pi * jn_zeros(0, 1)[0] ** 2
    print(
        f"a={RADIUS:g}, b={b:.12f}, upper bound at r=3: {exterior_bound(ENCLOSURE):.12f}"
    )
    print(f"v_1={v:.8f}, enclosure area={np.pi * ENCLOSURE**2:.8f}, 2v_1={2 * v:.8f}")
    check_measurements(b)
    make_figure(b)
