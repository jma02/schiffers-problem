"""One incident plane on the three-contact geometry in 145-contact-directions."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial.distance import cdist
from scipy.special import hankel1

# Use the opening figure's outgoing point-source solver and independent wall mesh.
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "numerics"))
from finite_list_setup_field import _green, _solve, _wall_residual


RADIUS = 0.25
RIPPLE = 0.05
ORDER = 3


def wall(angle):
    c, s = np.cos(angle), np.sin(angle)
    support = RADIUS * (1 + RIPPLE * np.cos(ORDER * angle))
    derivative = -RADIUS * RIPPLE * ORDER * np.sin(ORDER * angle)
    return support * c - derivative * s, support * s + derivative * c


def total(points, sources, weights):
    return np.exp(1j * points[:, 0]) + _green(points, sources) @ weights


def main():
    angles = np.linspace(0, 2 * np.pi, 721)
    directions = np.column_stack((np.cos(angles), np.sin(angles)))
    outer = RADIUS * (1 + RIPPLE) * directions
    geometry = np.column_stack(wall(angles))
    solution = _solve(wall, 180, 0.78, 0.05, 0.12)
    coarse = _solve(wall, 120, 0.72, 0.19, 0.31)
    reading = total(outer, *solution)
    refinement = np.max(np.abs(reading - total(outer, *coarse)))
    residual = _wall_residual(wall, *solution)
    # Rotate to make the mean conormal of the unperturbed disk positive.
    q0 = -2j / (np.pi * RADIUS * hankel1(0, RADIUS))
    rotation = q0.conjugate() / abs(q0)
    phase = (reading * rotation).real
    node_ids = np.array([0, 240, 480])
    nodes = angles[node_ids]
    moments = np.mean(np.exp(1j * np.outer(np.arange(1, 4), nodes)), axis=1)
    radial = geometry / np.linalg.norm(geometry, axis=1)[:, None]
    facing = RADIUS * (1 + RIPPLE) * radial
    sources, weights = solution
    smallest = np.inf
    for part in np.linspace(0, 1, 9):
        points = (1 - part) * geometry + part * facing
        distances = cdist(points, sources)
        # Derivative along a ray from the origin, at wave number one.
        differences = points[:, None, :] - sources[None, :, :]
        cosines = np.einsum("mni,mi->mn", differences, radial) / distances
        derivative = (1j * radial[:, 0] * np.exp(1j * points[:, 0])
                      - 0.25j * (hankel1(1, distances) * cosines) @ weights)
        smallest = min(smallest, np.min((rotation * derivative).real))
    print(f"Maximum independent wall residual {residual:.3g}")
    print(f"Maximum circle pressure change under refinement {refinement:.3g}")
    print(f"Largest contact pressure {max(abs(reading[node_ids])):.3g}")
    print(f"Least sampled rotated radial derivative in the gap {smallest:.6g}")
    print("Magnitudes of the first three contact moments", np.abs(moments))
    assert refinement < 1e-8 and residual < 1e-8
    assert np.max(abs(reading[node_ids])) < 1e-8 and smallest > 0
    assert np.max(abs(moments[:2])) < 1e-12 and abs(moments[2] - 1) < 1e-12

    with plt.rc_context({"font.family": "STIXGeneral", "mathtext.fontset": "stix",
                         "font.size": 10, "axes.titlesize": 11, "pdf.fonttype": 42}):
        fig, (shape, trace) = plt.subplots(1, 2, figsize=(6.4, 2.5),
                                          gridspec_kw={"width_ratios": [0.8, 1.5]},
                                          layout="constrained")
        shape.fill(*geometry.T, color="#d2dfe2", ec="#204e5a", label="Sound-soft solid")
        shape.plot(*outer.T, color="#a55332", ls="--", lw=1.3, label="Trial circle")
        shape.plot(*outer[node_ids].T, "o", mfc="white", mec="black", ms=5)
        shape.set(aspect="equal", title="Three wall contacts", xlim=(-0.31, 0.31))
        shape.set_axis_off()
        shape.legend(loc="upper center", bbox_to_anchor=(0.5, 0.03),
                     fontsize=8, ncol=2, frameon=False, columnspacing=0.8, handlelength=1.4)
        trace.plot(np.rad2deg(angles), abs(reading), color="#214f60", lw=1.6)
        trace.plot(np.rad2deg(nodes), abs(reading[node_ids]), "o", mfc="white", mec="black", ms=5)
        trace.set(title="Measured field on the trial circle", xlabel="Angle (degrees)",
                  ylabel="Total pressure magnitude", xlim=(-5, 365), xticks=(0, 120, 240, 360))
        trace.spines[["top", "right"]].set_visible(False)
        fig.savefig(HERE / "145-contact-check.pdf", metadata={"CreationDate":None,"ModDate":None})
        plt.close(fig)


if __name__ == "__main__":
    main()
