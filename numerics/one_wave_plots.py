"""Render the walkthrough figures from one_wave_demo.py --save data.npz."""
import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from scipy import optimize, special

from one_wave_demo import REFERENCE, ROOT, angles, centers


INK, SEA, RUST, GRID = "#173448", "#007878", "#BD5425", "#dbe5e8"
mpl.rcParams.update({
    "font.size": 9, "text.color": INK, "axes.labelcolor": INK,
    "axes.titlecolor": INK, "axes.edgecolor": "#b4c6ca",
    "axes.spines.right": False, "axes.spines.top": False,
    "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlepad": 8,
    "xtick.color": INK, "ytick.color": INK, "xtick.labelsize": 8,
    "ytick.labelsize": 8, "xtick.major.size": 2.4, "ytick.major.size": 2.4,
    "legend.frameon": False, "legend.fontsize": 8,
    "lines.linewidth": 1.5, "pdf.fonttype": 42, "axes.axisbelow": True,
})


def save(fig, target, name):
    fig.savefig(target / f"one_wave_{name}.pdf", bbox_inches="tight",
                pad_inches=0.03, dpi=280, metadata={"CreationDate": None})
    plt.close(fig)


def profile(target):
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 1.86), sharey=True)
    radius = np.linspace(0.045, 7.85, 1200)
    for a, beta, title in zip(ax, (0.0, 0.08), ("Regular reference", "Small inner wall")):
        def Z(r):
            return special.j1(r) + beta * special.y1(r)
        roots = (REFERENCE if not beta else
                 [optimize.brentq(Z, l, u)
                  for l, u in zip((0.045, REFERENCE[0]), REFERENCE)])
        a.set_title(title, loc="left")
        a.set_ylim(-0.48, 0.68)
        a.set_xlim(0, 8)
        a.axhline(0, color=INK, lw=0.65)
        a.axvspan(*roots, fc="#e4f2f0", ec="none")
        a.plot(radius, Z(radius), color=INK)
        a.set_xlabel(r"radius $r$")
        a.set_yticks([-0.4, 0, 0.4])
        for v, label, c in zip(roots, ("a", "b"), (SEA, RUST)):
            a.axvline(v, color=c, lw=0.8, ls=":")
            a.scatter([v], [0], color=c, edgecolor="white", s=31, zorder=4)
            a.text(v + (0.16 if v < 1 else 0), -0.41 if v < 1 else 0.49,
                   "$" + f"{label}={v:.3f}$", color=c,
                   ha="left" if v < 1 else "center", fontsize=8.5)
    ax[0].set_ylabel(r"$J_1(r)$")
    ax[1].set_ylabel(r"$J_1(r)+0.08\,Y_1(r)$")
    fig.subplots_adjust(wspace=0.22)
    save(fig, target, "profile")


def local_field(data, z):
    """Evaluate the common field between and outside the central walls."""
    phi, r = np.angle(z), abs(z)
    c = data["coeff"][1:]
    g = data["regular"]
    k = data["modes"]
    # Use signed Bessel order, as in one_wave_demo.py.
    result = np.zeros_like(z, dtype=complex)
    for m, v in zip(np.arange(len(g)) - len(g) // 2, g):
        result += v * special.jv(m, r) * np.exp(1j * m * phi)
    for m, v in zip(k, c / special.hankel1(k, data["h"])):
        result += v * special.hankel1(m, r) * np.exp(1j * m * phi)
    return result


def setup(data, target):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.92))
    loc = centers()
    a.set_title("The 367 common disks", loc="left")
    a.scatter(loc.real, loc.imag, c=INK, s=4.2, linewidths=0)
    a.set_xlim(-46, 46)
    a.set_ylim(-46, 46)
    ticks = np.arange(-40, 41, 20)
    a.set_xticks(ticks)
    a.set_yticks(ticks)
    a.grid(color=GRID, lw=0.45)
    a.annotate(r"$d$", xy=(-10, 0), xytext=(-20, 0), va="center", ha="center",
               color=INK, arrowprops=dict(arrowstyle="->", color=INK, lw=1.2))
    b.set_title("Pressure amplitude near the center", loc="left")
    cmap = LinearSegmentedColormap.from_list(
        "pressure", ["#071e36", "#185876", "#278d94", "#7ec4b1", "#f6df89"])
    # Evaluate in the fluid of the smaller obstacle.
    length = 9.5
    coord = np.linspace(-length, length, 286)
    z = coord[None, :] + 1j * coord[:, None]
    theta = angles(data["walls"].shape[1])
    mask = abs(z) >= np.interp(np.angle(z), theta, data["walls"][0], period=2*np.pi)
    amplitude = np.full(z.shape, np.nan)
    amplitude[mask] = abs(local_field(data, z[mask]))
    step = (coord[1]-coord[0])/2
    extent = (-length-step, length+step)*2
    img = b.imshow(amplitude, extent=extent, origin="lower", cmap=cmap,
                   interpolation="bilinear", vmin=0)
    cb = fig.colorbar(img, ax=b, fraction=0.048, pad=0.05)
    cb.set_label(r"$|U|$", rotation=0, labelpad=8)
    cb.outline.set_visible(False)
    b.set_xticks([-8, -4, 0, 4, 8])
    b.set_yticks([-8, -4, 0, 4, 8])
    for axes in (a, b):
        axes.set_aspect("equal")
        axes.set_xlabel(r"$x_1$")
        axes.set_ylabel(r"$x_2$", rotation=0, labelpad=8)
        for i, (wall, col) in enumerate(zip(data["walls"], (SEA, RUST))):
            w = wall * np.exp(1j * theta)
            if i == 0:
                axes.fill(w.real, w.imag, color="#d0ede8", lw=0)
            axes.plot(np.r_[w.real, w[0].real], np.r_[w.imag, w[0].imag],
                      color=col, linewidth=1.2 if axes is a else 1.5)
    b.text(0, 0, r"$K$", ha="center", va="center", color=SEA, fontsize=12)
    b.text(0, 8.12, r"$\partial W$", va="center", ha="center", color="white")
    fig.subplots_adjust(wspace=0.30)
    save(fig, target, "setup")


def degrees(a):
    a.set_xlim(0, 360)
    a.set_xticks(np.arange(0, 361, 90), [f"{i}°" for i in range(0, 361, 90)])


def verification(data, target):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.04))
    a.set_title("How far the two walls moved", loc="left")
    theta = np.rad2deg(angles(data["walls"].shape[1]))
    for i, (label, color) in enumerate(zip((r"$K$", r"$W$"), (SEA, RUST))):
        a.plot(theta, 1e3*(data["walls"][i] - REFERENCE[i]), color=color,
               label=label, lw=1.15)
    a.set_xlabel("angle around the central wall")
    a.set_ylabel(r"$10^3\,(r-r_{\rm circle})$")
    a.grid(color=GRID, lw=0.6)
    a.set_ylim(-9.5, 11.8)
    a.set_yticks([-8, -4, 0, 4, 8])
    degrees(a)
    a.legend(loc="upper center", ncol=2, borderaxespad=0.2)
    b.set_title("Error as more modes are kept", loc="left")
    b.semilogy(data["orders"], np.max(data["common"], axis=1),
               "o-", color=INK, ms=4, label="wall residual")
    b.semilogy(data["orders"], data["difference"], "s--", color=RUST,
               ms=3.4, label="far-field gap")
    b.legend(loc="upper right", handlelength=1.7, borderaxespad=0.15)
    b.grid(color=GRID, lw=0.6)
    b.set_xticks(data["orders"])
    b.set_yticks(10.0**np.arange(-15, -3, 3))
    b.set_ylim(5e-16, 1e-4)
    b.set_xlabel("highest paired angular order")
    b.set_ylabel("sampled maximum")
    fig.subplots_adjust(wspace=0.34)
    save(fig, target, "verification")


def patterns(data, target):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 1.86))
    theta = np.rad2deg(data["theta"])
    for axes, part, title in ((a, np.real, "Real part of the far field"),
                               (b, np.imag, "Imaginary part of the far field")):
        axes.set_title(title, loc="left")
        axes.plot(theta, part(data["far"][0]), color=SEA, label=r"$A\cup K$", lw=1.45)
        axes.plot(theta, part(data["far"][1]), color=RUST, label=r"$A\cup W$",
                  lw=1.0, linestyle=(0, (3, 4)))
        degrees(axes)
        axes.grid(color=GRID, lw=0.6)
        axes.set_xlabel("observation angle")
    a.set_ylim(-32, 22)
    b.set_ylim(-9, 16)
    a.legend(ncol=2, loc="upper center", handlelength=2.2, borderaxespad=0.25)
    fig.subplots_adjust(wspace=0.22)
    save(fig, target, "patterns")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("--target", type=Path, default=ROOT)
    args = parser.parse_args()
    args.target.mkdir(exist_ok=True, parents=True)
    with np.load(args.data) as saved:
        profile(args.target)
        setup(saved, args.target)
        verification(saved, args.target)
        patterns(saved, args.target)
