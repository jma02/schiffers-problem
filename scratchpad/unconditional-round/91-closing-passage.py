"""Draw the two separate sound-soft measurements in a meridian section."""

from pathlib import Path as FilePath

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, PathPatch
from matplotlib.path import Path
from matplotlib.transforms import Affine2D


INK = "#243541"
WALL = "#374e60"
MATERIAL = "#c5cfd4"
FLUID = "#d7eeea"
REFERENCE = "#417b79"
WAVE = "#285d89"
R = 1.12


def buried_outline():
    """Walk around the solid from the left lip, then down and back up the bore."""
    arc = Path.arc(104, 436)              # Leave the north polar cap open.
    points = list(0.98 * arc.vertices)
    codes = list(arc.codes)

    def line(x, y):
        points.append((x, y))
        codes.append(Path.LINETO)

    def curve(a, b, c):
        points.extend((a, b, c))
        codes.extend((Path.CURVE4,) * 3)

    lip_x, lip_y = points[-1]
    control = (lip_x - 0.07, lip_y + 0.07 * np.tan(np.deg2rad(14)))
    curve(control, (0.095, 0.966), (0.095, 0.83))
    line(0.095, 0.32)
    curve((0.095, 0.23), (0.13, 0.18), (0.22, 0.18))
    line(0.43, 0.18)
    curve((0.52, 0.18), (0.56, 0.15), (0.56, 0.05))
    line(0.56, -0.26)
    curve((0.56, -0.36), (0.515, -0.4), (0.41, -0.4))
    line(-0.41, -0.4)
    curve((-0.515, -0.4), (-0.56, -0.36), (-0.56, -0.26))
    line(-0.56, 0.05)
    curve((-0.56, 0.15), (-0.52, 0.18), (-0.43, 0.18))
    line(-0.22, 0.18)
    curve((-0.13, 0.18), (-0.095, 0.23), (-0.095, 0.32))
    line(-0.095, 0.83)
    curve((-0.095, 0.966), (-control[0], control[1]), points[0])
    points.append(points[0])
    codes.append(Path.CLOSEPOLY)
    return Path(points, codes)


def plane_arrows(ax, center):
    for dx in (-0.18, 0, 0.18):
        ax.annotate("", xy=(center + dx, -1.19), xytext=(center + dx, -1.58),
                    arrowprops=dict(arrowstyle="-|>", color=WAVE, lw=1.15,
                                    mutation_scale=9, shrinkA=0, shrinkB=0))


def label(ax, text, anchor, position, color=INK):
    ax.annotate(text, xy=anchor, xytext=position, color=color, ha="left",
                va="center", fontsize=9, linespacing=1.1,
                arrowprops=dict(arrowstyle="-", color=color, lw=0.8,
                                shrinkA=3, shrinkB=0))


def main():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "text.color": INK, "pdf.fonttype": 42})
    fig, ax = plt.subplots(figsize=(7.25, 3.45))
    fig.subplots_adjust(left=0.015, right=0.995, bottom=0.03, top=0.98)
    left, right = -1.58, 1.2
    ax.set(xlim=(-3.03, 3.63), ylim=(-1.81, 1.57), aspect="equal")
    ax.axis("off")

    ax.text(left, 1.37, r"Closed ball $O$", ha="center", weight="semibold", fontsize=12)
    ax.text(right, 1.37, r"Buried solid $K$", ha="center", weight="semibold", fontsize=12)
    ax.add_patch(Circle((left, 0), R, facecolor=MATERIAL, edgecolor=WALL, lw=1.55))
    ax.text(left, -0.02, "Sound-soft\nmaterial", ha="center", va="center", linespacing=1.2)
    label(ax, r"Physical $\partial O$", (left + 0.66, -0.905), (left + 0.78, -1.14))

    ax.add_patch(Circle((right, 0), R, facecolor=FLUID, edgecolor=REFERENCE,
                        lw=1, linestyle=(0, (3.4, 3.0))))
    wall_transform = Affine2D().translate(right, 0) + ax.transData
    ax.add_patch(PathPatch(buried_outline(), transform=wall_transform, facecolor=MATERIAL,
                           edgecolor=WALL, lw=1.55, joinstyle="round"))
    ax.text(right, -0.11, "Buried cavity", fontsize=8.8, ha="center", va="center")
    ax.text(right - 0.02, -0.68, "Material", fontsize=9, ha="center", va="center")
    label(ax, "Open axial\npassage", (right + 0.018, 0.48), (right + 1.24, 0.25))
    label(ax, r"$\partial O$ for" + "\nreference only",
          (right + 0.864, 0.713), (right + 1.24, 0.83), REFERENCE)
    label(ax, "Thin outer\nfluid collar",
          (right + 1.023, -0.24), (right + 1.24, -0.39), REFERENCE)

    plane_arrows(ax, left)
    plane_arrows(ax, right)
    ax.text((left + right) / 2, -1.49, r"One incident plane, direction $d$",
            fontsize=9.5, ha="center", va="center", color=WAVE)
    fig.savefig(FilePath(__file__).with_suffix(".pdf"),
                metadata={"Title": "Closing axial passage in a strictly buried obstacle",
                          "CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
