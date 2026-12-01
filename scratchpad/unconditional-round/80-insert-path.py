"""Check a path across the whole proposed insert band, at the saved native wave."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import factorial, jv

HERE = Path(__file__).resolve().parent
from path_bounds import ESCAPE_VERTICES, RECORD, check_line, chord_minimum, field_at, native_solution
from counterexample_combined_layer_check import grid
from counterexample_exponential_curvature_insert import curvature_coefficients, profile_from_spectrum

INNER, OUTER, TRACE = 0.55, 1.45, 1.55


def check(nodes, angle, record, draw, adapted=False):
    k = record["k"]
    solution = native_solution(record, nodes, adapted)
    curves = solution.boundaries
    assert min(np.min(abs(c.points)) for c in curves) > TRACE
    phi = grid(384)
    trace = field_at(solution, TRACE * np.exp(1j * phi))
    m = np.arange(-50, 51)
    a = (np.fft.fft(trace) / len(trace))[m] / jv(abs(m), k * TRACE)
    radii = np.linspace(INNER, OUTER, 401)
    angles = grid(720)
    field = (jv(abs(m), k*radii[:, None]) * a) @ np.exp(1j * np.outer(m, angles))
    if angle is None:
        angle = angles[np.argmax(np.min(abs(field), axis=0))]
    coeff = a * np.exp(1j * m * angle)
    fine = np.linspace(INNER, OUTER, 8193)
    values = jv(abs(m), k * fine[:, None]) @ coeff

    # For integer n>=0, the Poisson integral gives |J_n(x)| <= (x/2)^n/n!.
    # Its real-angle integral also gives |J_n(x)| <= 1.
    def bound(order):
        n = abs(order)
        return np.minimum(1., (k*OUTER/2)**n / factorial(n))

    second = (k/2)**2 * np.sum(abs(a) * (bound(abs(m)-2) + 2*bound(m) + bound(abs(m)+2)))
    lower = chord_minimum(values) - second * (fine[1]-fine[0])**2 / 8
    direct = field_at(solution, radii * np.exp(1j * angle))
    expansion_error = np.max(abs(direct - (jv(abs(m), k*radii[:, None]) @ coeff)))
    near = np.argmin(abs(values))
    _, layer_lower, _ = check_line(solution, np.linspace(INNER, OUTER, 2049)*np.exp(1j*angle))
    print(f"{nodes} {'adapted' if adapted else 'balanced'} nodes   angle {np.rad2deg(angle):.2f}°   closest radius {fine[near]:.6f}   "
          f"truncated bound {lower:.8f}   finite-layer bound {layer_lower:.8f}   "
          f"sampled layer error {expansion_error:.2e}",
          flush=True)
    assert expansion_error < 1e-7
    if draw:
        fig, (setup, map_ax, profile) = plt.subplots(
            1, 3, figsize=(10.8, 3.2),
            gridspec_kw={"width_ratios": [1, 1.18, 1]}, layout="constrained")
        for wall in curves:
            setup.fill(wall.points.real, wall.points.imag, color="#42494b", lw=0)
        points = ESCAPE_VERTICES
        setup.plot(points.real, points.imag, color="#bf502d", lw=1.6)
        setup.plot(0, 0, "o", color="#bf502d", ms=3)
        setup.add_patch(plt.Circle((0, 0), 1.75, fill=False, ec="#20576b", lw=1.3))
        setup.set(aspect="equal", xlabel=r"$x_1$", ylabel=r"$x_2$", title="Path from the center to the exterior")
        angular = np.linspace(0, 2*np.pi, len(angles)+1)
        x = np.outer(radii, np.cos(angular))
        y = np.outer(radii, np.sin(angular))
        amplitude = np.column_stack([abs(field), abs(field[:, 0])])
        levels = np.linspace(0, np.percentile(amplitude, 99), 25)
        contours = map_ax.contourf(x, y, amplitude, levels=levels, cmap="cividis", extend="max")
        contours.set_edgecolor("face")
        fig.colorbar(contours, ax=map_ax, shrink=.78, label=r"$|U_K|$", ticks=[0, .4, .8, 1.2, 1.6])
        scale, *params = record["insert_parameters"]
        shape = profile_from_spectrum(angular, curvature_coefficients(record["insert_ripple"], *params))
        oval = (scale/k) * np.exp(1j * record["insert_orientation"]) * shape
        map_ax.plot(oval.real, oval.imag, "--", c="white", lw=1.3, label="Saved insert")
        for degrees in (60, 150, 240, 330):
            spoke = 1.75 * np.exp(1j*np.deg2rad(degrees))
            map_ax.plot([0, spoke.real], [0, spoke.imag], lw=.8, ls=":", color="#5f5c59")
        map_ax.add_patch(plt.Circle((0, 0), 1.75, fill=False, ec="#5f5c59", lw=.85,
                                    label="Test circle"))
        line = radii*np.exp(1j*angle)
        map_ax.plot(line.real, line.imag, c="#ef6a37", lw=2)
        map_ax.set(aspect="equal", xlabel=r"$x_1$", ylabel=r"$x_2$", title="Four sectors in the central fluid")
        map_ax.legend(loc="upper center", bbox_to_anchor=(0.5,-0.19), ncol=2, fontsize=8,
                      facecolor="#24415a", labelcolor="white")
        profile.plot(fine, abs(values), color="#20576b", lw=1.8)
        profile.plot(fine[near], abs(values[near]), "o", color="#c74b1c")
        profile.annotate(f"{abs(values[near]):.3f}", (fine[near], abs(values[near])), xytext=(9, 9),
                         textcoords="offset points")
        profile.set(xlabel="Radius along the orange ray", ylabel="Total pressure magnitude",
                    title=f"Cut across the band at {np.rad2deg(angle):g}°", xlim=(INNER, OUTER), ylim=(0,None))
        profile.spines[["right", "top"]].set_visible(False)
        fig.savefig(HERE / "80-insert-path.pdf", metadata={"CreationDate":None,"ModDate":None})
        plt.close(fig)
    return angle, lower


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", nargs="+", type=int, default=[1400, 1900, 2400, 3000])
    parser.add_argument("--adapted", nargs="*", type=int, default=[2100, 2580, 3000])
    args = parser.parse_args()
    data = json.loads(RECORD.read_text())
    angle = None
    for j, n in enumerate(args.nodes):
        angle, lower = check(n, angle, data, j == len(args.nodes) - 1)
    for n in args.adapted:
        check(n, angle, data, False, adapted=True)
