"""Compare two disk locations at k=1 with the incident plane and receivers fixed."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from finite_list_disks import scattered_field
from finite_list_measurement import far_field


def check_translation(modes, shift):
    angles = np.radians([0, 60, 90, 180, 240])
    radii = np.array([100.0, 1000.0, 10000.0])
    centered = far_field(modes, angles)
    shifted = np.exp(1j * shift * (1 - np.cos(angles))) * centered
    errors = []
    for angle, expected in zip(angles, shifted):
        # Evaluate w at the fixed laboratory receiver using disk-centered coordinates.
        receiver = radii * np.exp(1j * angle) - shift
        distances, bearings = np.abs(receiver), np.angle(receiver)
        local_values = np.diag(scattered_field(modes, distances, bearings))
        readings = np.sqrt(radii) * np.exp(-1j * radii) * np.exp(1j * shift) * local_values
        errors.append(abs(readings - expected))
    maximum_errors = np.max(errors, axis=0)
    assert np.all(maximum_errors[1:] < 0.11 * maximum_errors[:-1])
    assert maximum_errors[-1] < 2e-4
    assert np.allclose(shifted[[0, 3]], centered[[0, 3]] * [1, -1], atol=1e-14, rtol=0)
    for degree, original, moved in zip(np.degrees(angles), centered, shifted):
        print(f"{degree:3.0f} degrees: centered {original:.8f}, shifted {moved:.8f}")
    for radius, error in zip(radii, maximum_errors):
        print(f"r={radius:g}: maximum corrected finite-range error {error:.8g}")


def main():
    shift = np.pi / 2  # One quarter wavelength at k=1, along the incident direction.
    modes = np.arange(25)
    check_translation(modes, shift)
    degrees = np.linspace(0, 360, 721)
    angles = np.radians(degrees)
    centered = far_field(modes, angles)
    shifted = np.exp(1j * shift * (1 - np.cos(angles))) * centered
    assert np.max(abs(abs(shifted) - abs(centered))) < 5e-15

    plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix",
                         "font.size": 9.6, "pdf.fonttype": 42})
    fig, (magnitude, real_part) = plt.subplots(1, 2, figsize=(6.35, 2.2))
    fig.subplots_adjust(left=0.063, right=0.984, bottom=0.22, top=0.76, wspace=0.30)
    teal, rust = "#20576B", "#994F28"
    for axis, original, moved in ((magnitude, abs(centered), abs(shifted)),
                                  (real_part, centered.real, shifted.real)):
        # A thinner dashed line leaves the solid line visible where they coincide.
        axis.plot(degrees, original, color=teal, lw=2.15, label="Centered disk")
        axis.plot(degrees, moved, color=rust, lw=1.35, ls=(0, (4, 3)),
                  label=r"Disk shifted by $\lambda/4$")
        axis.spines[["top", "right"]].set_visible(False)
        axis.tick_params(length=2.5, labelsize=8.4, pad=2.0)
        axis.set(xlim=(0, 360), xticks=[0, 90, 180, 270, 360])
    magnitude.set(ylim=(0.55, 0.89), yticks=[0.6, 0.7, 0.8])
    magnitude.set_title(r"Magnitude $|F(\theta)|$", fontsize=10.0, pad=4)
    real_part.set(ylim=(-1.04, 0.84), yticks=[-1, -0.5, 0, 0.5])
    real_part.set_title(r"Real part $\mathrm{Re}\,F(\theta)$", fontsize=10.0, pad=4)
    real_part.axhline(0, color="#989D9E", lw=0.55, zorder=0)
    real_part.scatter(0, centered[0].real, s=15, facecolor="white", edgecolor=teal,
                      linewidth=0.9, zorder=3, clip_on=False)
    real_part.annotate("Forward", (0, centered[0].real), xytext=(4, 14),
                       textcoords="offset points", fontsize=8.0)
    back = len(degrees) // 2
    real_part.plot([180, 180], [centered[back].real, shifted[back].real],
                   color="#909499", ls=":", lw=0.75, zorder=0)
    real_part.scatter(180, centered[back].real, s=15, color=teal, zorder=3)
    real_part.scatter(180, shifted[back].real, s=15, color=rust, zorder=3)
    real_part.annotate("Backscatter", (180, shifted[back].real), xytext=(0, 5),
                       textcoords="offset points", ha="center", fontsize=8.0)
    fig.legend(*magnitude.get_legend_handles_labels(), loc="upper center", ncol=2,
               frameon=False, fontsize=9, handlelength=2.7, columnspacing=2.0,
               bbox_to_anchor=(0.5, 1.017))
    fig.supxlabel("Observation angle (degrees)", y=0.027, fontsize=9.4)
    fig.savefig(Path(__file__).with_suffix(".pdf"),
                metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
