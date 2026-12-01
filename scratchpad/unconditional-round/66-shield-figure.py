"""Draw the remote shield at scale s=1. Only its geometry is represented.

Run with NumPy, SciPy, and Matplotlib. The vector PDF is placed beside this file.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Patch
from scipy.optimize import brentq


INK = "#243744"
SHIELD_FILL = "#b6c9d3"
SHIELD_EDGE = "#4a6575"
EXTERIOR_PATH = "#007b70"
CAVITY = "#e4f1ef"
FIRST_DISK = "#764921"
SECOND_DISK = "#9f382b"
ALTERNATIVES = ((0.17, FIRST_DISK, "-"), (0.32, SECOND_DISK, (0, (3.4, 1.8))))


def shield_boundary():
    """Parametrize the upper quartic by u=x²+y²−1, so y=u² and x²=1+u−u⁴."""
    def x_squared(u):
        return 1 + u - u**4

    u_min = brentq(x_squared, -1, 0)
    u_max = brentq(x_squared, 1, 2)
    endpoints = np.array([u_min, 0.0, u_max])
    # Insert the two equatorial contact points exactly, including at h=0.
    segments = []
    for left, right in zip(endpoints[:-1], endpoints[1:]):
        angle = np.linspace(0, np.pi, 240)
        segments.append(left + (right - left) * (1 - np.cos(angle)) / 2)
    u = np.concatenate((segments[0], segments[1][1:]))
    x_right = np.sqrt(np.maximum(0, x_squared(u)))
    x_right[[0, -1]] = 0.0
    y_right = u**2
    x = np.concatenate((x_right, -x_right[-2::-1]))
    y = np.concatenate((y_right, y_right[-2::-1]))
    assert np.max(np.abs((x**2 + y**2 - 1) ** 2 - y)) < 2e-11

    # u≤0 is the roof of the enclosed fluid at closure, from the axis to x=1.
    inner = u <= 0
    cavity_x = np.concatenate((-x_right[inner][::-1], x_right[inner][1:]))
    cavity_y = np.concatenate((y_right[inner][::-1], y_right[inner][1:]))
    return x, y, cavity_x, cavity_y


def draw_panel(ax, geometry, gap, title):
    x, y, cavity_x, cavity_y = geometry
    if gap == 0:
        ax.fill_between(cavity_x, -cavity_y, cavity_y, color=CAVITY, zorder=0)
    for sign in (1, -1):
        ax.fill(x, sign * (y + gap), facecolor=SHIELD_FILL, edgecolor=SHIELD_EDGE,
                linewidth=1.0, joinstyle="round", zorder=1)
    for radius, color, style in ALTERNATIVES:
        ax.add_patch(Circle((0, 0), radius, facecolor="none", edgecolor=color,
                            linestyle=style, linewidth=1.35, zorder=3))

    if gap > 0:
        for side in (-1, 1):
            ax.annotate("", xy=(side * 0.51, 0), xytext=(side * 1.4, 0),
                        arrowprops={"arrowstyle": "-|>", "color": EXTERIOR_PATH,
                                    "linewidth": 1.1, "mutation_scale": 8,
                                    "shrinkA": 0, "shrinkB": 0}, zorder=4)
    else:
        ax.scatter([-1, 1], [0, 0], s=11, color=INK, zorder=5)
    ax.set_title(title, fontsize=10.2, color=INK, pad=1.2)
    ax.set(xlim=(-1.5, 1.5), ylim=(-1.75, 1.75), aspect="equal")
    ax.set_axis_off()


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42,
                         "text.color": INK, "hatch.linewidth": 0.6})
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 3.42))
    fig.subplots_adjust(left=0.035, right=0.965, bottom=0.245, top=0.89, wspace=0.08)
    geometry = shield_boundary()
    panels = ((0.18, r"Open   $h=0.18$"), (0.03, r"Narrow   $h=0.03$"),
              (0.0, r"Sealed   $h=0$"))
    for ax, (gap, title) in zip(axes, panels):
        draw_panel(ax, geometry, gap, title)
    footers = (r"Exterior access along $y=0$", r"Two openings of height $2h$",
               r"Contact at $(\pm1,0)$")
    for ax, note in zip(axes, footers):
        ax.text(0.5, -0.025, note, transform=ax.transAxes, ha="center", va="top",
                fontsize=8.4, color=INK)

    legend = [Patch(facecolor=SHIELD_FILL, edgecolor=SHIELD_EDGE, label="Common shield"),
              Line2D([], [], color=FIRST_DISK, linewidth=1.5, label=r"Fixed $D_1$  ($r=0.17$)"),
              Line2D([], [], color=SECOND_DISK, linewidth=1.5, linestyle=ALTERNATIVES[1][2],
                     label=r"Fixed $D_2$  ($r=0.32$)")]
    fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(0.5, 0.083),
               frameon=False, ncol=3, columnspacing=1.6, handlelength=2.1,
               handletextpad=0.55, fontsize=8.6)
    fig.text(0.5, 0.045, r"Geometry only ($s=1$). The inner obstacle is either $D_1$ or $D_2$.",
             ha="center", va="center", fontsize=8.5)
    output = Path(__file__).with_suffix(".pdf")
    fig.savefig(output, metadata={"Title": "Geometry of an open and sealed common shield",
                                  "Subject": "Geometric schematic at scale s=1, with fixed alternative inner disks.",
                                  "CreationDate": None, "ModDate": None})
    plt.close(fig)
    print(output)


if __name__ == "__main__":
    main()
