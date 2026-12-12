"""Plot the exact dyadic centers used by the two existence certificates."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle
from scipy.special import jn_zeros

from one_wave_plots import INK, SEA, RUST, GRID, save

HERE = Path(__file__).resolve().parent
CERT = HERE.parent / "verification" / "one_wave"


def render():
    fig, panels = plt.subplots(1, 2, figsize=(7.2, 3.18))
    for ax, (n, radius) in zip(panels, ((500, 52), (1790, 40))):
        xy = np.loadtxt(CERT / f"centers_{n}.csv", delimiter=",", skiprows=1,
                        dtype=np.int64) / 2**48
        assert xy.shape == (n, 2)
        assert np.max(np.hypot(*xy.T)) < radius
        ax.set_title(f"{n:,} common disks" + r"   ·   $kR=" + str(radius) + r"$",
                     loc="left")
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlim(-58, 58)
        ax.set_ylim(-56, 56)
        ax.set_axisbelow(True)
        ax.grid(color=GRID, linewidth=0.4)
        ax.set_xticks(range(-40, 41, 20))
        ax.set_yticks(range(-40, 41, 20))
        ax.set_xlabel(r"$kx$")
        ax.set_ylabel(r"$ky$", rotation=0, labelpad=10)
        ax.add_patch(Circle((0, 0), radius, fill=False,
                            linestyle=(0, (2.7, 2)), edgecolor="#6F8B93",
                            linewidth=0.85, zorder=2))
        ax.scatter(*xy.T, s=3.3 if n == 500 else 1.65, c=INK, linewidths=0, zorder=3)
        a, b = jn_zeros(1, 2)
        ax.add_patch(Circle((0, 0), b, facecolor="#fce9db", edgecolor=RUST, lw=1.0))
        ax.add_patch(Circle((0, 0), a, facecolor="#a0ded6", edgecolor=SEA, lw=1.0))
        ax.annotate("", xy=(-11, 0), xytext=(-25, 0),
                    arrowprops=dict(arrowstyle="-|>", color=SEA, lw=1.2))
        ax.text(-18, 3.2, r"$d$", ha="center", color=SEA)
    fig.subplots_adjust(wspace=0.35)
    save(fig, HERE, "certified")


if __name__ == "__main__":
    render()
