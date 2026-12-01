"""Boundary work of two planar soft disks from one traveling plane.

Run with python 109-disk-work.py (NumPy, SciPy and Matplotlib). The outgoing
convention is U^s = exp(ikr) F(theta) / sqrt(r) + O(r^(-3/2)). The incident
wave is exp(ikx), and q_W is the derivative toward increasing radius at r=1.
The script compares two floating-point evaluations and writes a vector PDF.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle
from scipy.optimize import brentq
from scipy.special import h1vp, hankel1, jn_zeros, jv, jvp


K = jn_zeros(1, 1)[0]
RADIUS = 0.65
LAST_CENTER = 0.343
OUTPUT = Path(__file__).with_suffix(".pdf")


def receiver_model(radius, cutoff, samples):
    """Return work and rms pattern difference as functions of the disk center.

    For angular mode m the reduced pattern A = F / C is (-i)^m times the
    outgoing Hankel coefficient, with C = sqrt(2/(pi*k))*exp(-i*pi/4).
    The Wronskian gives (q_W)_m = -2i*i^m / (pi*H_m(k)). Parseval therefore
    evaluates the complex work as sum_m (2i/pi)*(H_m/conj(H_m))*(A_P-A_W)_m.
    """
    if samples < 2 * cutoff + 1:
        raise ValueError("The receiver grid must resolve the retained modes")
    modes = np.arange(-cutoff, cutoff + 1)
    angles = 2 * np.pi * np.arange(samples) / samples
    harmonics = np.exp(1j * np.outer(angles, modes))
    reference_hankel = hankel1(modes, K)
    reference = harmonics @ (-jv(modes, K) / reference_hankel)
    centered = harmonics @ (-jv(modes, K * radius) / hankel1(modes, K * radius))
    work_weights = (2j / np.pi) * reference_hankel / reference_hankel.conj()
    translation_phase = 1j * K * (1 - np.cos(angles))

    def evaluate(center):
        difference = np.exp(center * translation_phase) * centered - reference
        coefficients = np.fft.fft(difference) / samples
        work = np.dot(work_weights, coefficients[modes])
        far_rms = np.sqrt(2 / (np.pi * K) * np.mean(abs(difference) ** 2))
        return work, far_rms

    return evaluate


def direct_work(center, radius, cutoff, samples):
    """Integrate U_P * conj(q_W) directly on the unit circle.

    Evaluate the incident plane exactly at the boundary nodes and the scattered
    field in polar coordinates about P. Differentiate the reference disk's
    radial Bessel series directly. Symmetry pairs modes m and -m as cosines.
    """
    theta = 2 * np.pi * np.arange(samples) / samples
    boundary = np.exp(1j * theta)
    local = boundary - center
    modes = np.arange(cutoff + 1)
    multiplicity = np.where(modes == 0, 1, 2)
    plane = multiplicity * 1j ** modes
    radial_ratio = jv(modes, K * radius) / hankel1(modes, K * radius)
    around_candidate = np.cos(np.outer(np.angle(local), modes))
    outgoing = hankel1(modes, K * abs(local)[:, None])
    total = np.exp(1j * K * boundary.real)
    total -= np.exp(1j * K * center) * ((around_candidate * outgoing) @ (plane * radial_ratio))

    reference_ratio = jv(modes, K) / hankel1(modes, K)
    derivative = K * (jvp(modes, K) - reference_ratio * h1vp(modes, K))
    conormal = np.cos(np.outer(theta, modes)) @ (plane * derivative)
    return np.mean(total * conormal.conj())


def verify():
    print(f"k = j_1,1 = {K:.14f}; radius {RADIUS}; minimum gap {1 - RADIUS - LAST_CENTER:.6f}")
    print("Endpoint convergence: cutoff  angles   Fourier real work      direct real work       |complex difference|")
    for cutoff, samples in ((8, 32), (12, 64), (18, 128), (32, 512)):
        receiver = receiver_model(RADIUS, cutoff, samples)
        work, _ = receiver(LAST_CENTER)
        direct = direct_work(LAST_CENTER, RADIUS, cutoff, samples)
        print(f"{cutoff:26d} {samples:7d} {work.real:21.15f} {direct.real:21.15f} {abs(work - direct):18.3g}")

    receiver = receiver_model(RADIUS, 32, 512)
    crossing = brentq(lambda c: receiver(c)[0].real, 0, LAST_CENTER, xtol=1e-15)
    points = np.array([0, 0.10, 0.20, 0.28, 0.30, crossing, 0.32, LAST_CENTER])
    checks = np.array([direct_work(c, RADIUS, 36, 1024) for c in points])
    fourier = np.array([receiver(c)[0] for c in points])
    assert np.max(abs(checks - fourier)) < 2e-12
    assert fourier[0].real > 2.25 and fourier[-1].real < -0.0437
    print(f"Centered work {fourier[0].real:.13f}, zero at c = {crossing:.13f}")
    print(f"Maximum complex discrepancy across {len(points)} checks: {max(abs(checks - fourier)):.3g}")
    print(f"Physical far-field rms difference at that zero: {receiver(crossing)[1]:.12f}")

    modes = np.arange(-32, 33)
    slope = np.sum(abs(2 / (np.pi * hankel1(modes, K))) ** 2)
    print(f"Centered radius 1-h: predicted work/h -> mean |q_W|² = {slope:.12f}")
    for h in (1e-2, 1e-3, 1e-4):
        numerical = direct_work(0, 1 - h, 32, 256).real / h
        print(f"  h={h:.0e}   work/h={numerical:.10f}")
    return receiver, crossing, points, checks.real


def draw(receiver, crossing, points, checks):
    ink, teal, rust, grid = "#263943", "#096968", "#A44227", "#DDE3E2"
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 10,
        "axes.titleweight": "semibold", "font.family": "DejaVu Sans",
        "axes.labelcolor": ink, "text.color": ink, "xtick.color": ink,
        "ytick.color": ink, "pdf.fonttype": 42,
    })
    fig, (geometry, full, zoom) = plt.subplots(
        1, 3, figsize=(9.0, 2.85),
        gridspec_kw={"width_ratios": [0.91, 1.24, 1.05]},
    )
    fig.subplots_adjust(left=.024, right=.983, bottom=.23, top=.85, wspace=.41)

    geometry.add_patch(Circle((0, 0), 1, fc="#EFF4F3", ec=ink, lw=1.4))
    geometry.add_patch(Circle((LAST_CENTER, 0), RADIUS, fc="#ACD3D0", ec=teal, lw=1.5))
    geometry.plot([0, LAST_CENTER], [0, 0], color=ink, lw=.85)
    geometry.scatter([0, LAST_CENTER], [0, 0], s=9, color=ink, zorder=3)
    geometry.text(LAST_CENTER / 2, -.08, "$c$", ha="center", va="top")
    geometry.text(-.63, -.19, "$W$", ha="center", fontsize=12)
    geometry.text(.52, .22, "$P$", ha="center", fontsize=12)
    geometry.annotate("", xy=(-.69, .54), xytext=(-1.28, .54),
                      arrowprops={"arrowstyle": "-|>", "color": ink, "lw": 1.15})
    geometry.text(-1.26, .68, "$e^{ikx}$", fontsize=9)
    geometry.set(aspect="equal", xlim=(-1.32, 1.06), ylim=(-1.04, 1.04),
                 title="Reference and test disks")
    geometry.text(.5, -.21, "$k=j_{1,1}$, test radius $0.65$\nGap $0.007$ at $c=0.343$", transform=geometry.transAxes,
                  ha="center", fontsize=8)
    geometry.axis("off")

    centers = np.linspace(0, LAST_CENTER, 401)
    curve = np.array([receiver(c)[0].real for c in centers])
    for ax in (full, zoom):
        ax.grid(axis="y", color=grid, lw=.6)
        ax.axhline(0, color=ink, lw=.8)
        ax.plot(centers, curve, color=teal, lw=1.9, label="Far-field formula")
        ax.scatter(points, checks, s=18, facecolor="white", edgecolor=teal,
                   lw=1, zorder=4, label="Wall integral")
        ax.set_xlabel("Downwave center shift $c$")
        ax.spines[["right", "top"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#84908F")
        ax.tick_params(length=3)
    full.set(xlim=(-.008, .352), ylim=(-.17, 2.5), xticks=[0, .1, .2, .3],
             yticks=[0, .5, 1, 1.5, 2], title="Work from one incident plane",
             ylabel=r"Mean of $\mathrm{Re}(U_P\,\overline{\partial_r U_W})$")
    full.legend(loc="upper right", fontsize=7.8, frameon=False, handlelength=1.8)
    zoom.set(xlim=(.281, .347), ylim=(-.057, .088), xticks=[.29, .31, .33],
             yticks=[-.04, 0, .04, .08], title="Sign change before contact")
    zoom.annotate(f"$c={crossing:.5f}$", (crossing, 0), xytext=(.295, .050),
                  ha="left", fontsize=8, arrowprops={"arrowstyle": "-", "lw": .7, "color": ink})
    zoom.scatter([LAST_CENTER], [checks[-1]], color=rust, s=23, zorder=5)
    zoom.annotate(f"{checks[-1]:.5f}".replace("-", "−"), (LAST_CENTER, checks[-1]),
                  xytext=(.342, -.025), ha="right", fontsize=8, color=rust)
    fig.savefig(OUTPUT, metadata={"Title": "Boundary work under disk translation",
                                  "CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    draw(*verify())
