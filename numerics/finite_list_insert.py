"""Plot the stored two- and three-component geometries or repeat the forward solves.

The figure uses NumPy, SciPy, and Matplotlib. The verification uses NumPy
and SciPy and the existing combined-field solver. Run from the repository root:

    python numerics/finite_list_insert.py
    python numerics/finite_list_insert.py --verify 1400 1900 2400
    python numerics/finite_list_insert.py --verify 1680 2100 2580 --adapt
"""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys


SCRATCH = Path(__file__).resolve().parents[1] / "scratchpad"
RECORD = SCRATCH / "counterexample_direct_far_candidate.json"
PDF = Path(__file__).resolve().with_suffix(".pdf")


def verify(nodes, adapted):
    # Match the angular and boundary grids used for the two published checks.
    method = (
        ["--angles", "651", "--wall", "130", "--adapt"]
        if adapted
        else ["--angles", "901", "--wall", "152", "--independent"]
    )
    subprocess.run(
        [
            sys.executable,
            str(SCRATCH / "counterexample_direct_far_control.py"),
            "--record",
            str(RECORD),
            "--verify",
            "--nodes",
            *map(str, nodes),
            *method,
        ],
        env={**os.environ, "OPENBLAS_NUM_THREADS": "1"},
        check=True,
    )


def draw(output):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch, Rectangle
    import numpy as np

    sys.path.insert(0, str(SCRATCH))
    from counterexample_exponential_curvature_insert import (
        curvature_coefficients,
        profile_from_spectrum,
    )
    from counterexample_product_gap_control import native_boundaries

    record = json.loads(RECORD.read_text())
    wavelength = 2 * np.pi / record["k"]
    bodies = [b.points / wavelength for b in native_boundaries(record, 2048)]
    scale, *coefficients = record["insert_parameters"]
    curvature = curvature_coefficients(record["insert_ripple"], *coefficients)
    angles = np.linspace(0, 2 * np.pi, 1024, endpoint=False)
    insert = (
        scale
        / record["k"]
        / wavelength
        * np.exp(1j * record["insert_orientation"])
        * profile_from_spectrum(angles, curvature)
    )

    plt.rcParams.update(
        {
            "font.family": "STIXGeneral",
            "font.size": 10,
            "mathtext.fontset": "stix",
            "pdf.fonttype": 42,
            "hatch.linewidth": 0.55,
        }
    )
    fig = plt.figure(figsize=(6.1, 2.2))
    full = fig.add_axes((0.015, 0.13, 0.46, 0.76))
    zoom = fig.add_axes((0.52, 0.13, 0.46, 0.76))
    zoom_x, zoom_y = 2.3, 1.45
    shared_style = dict(facecolor="#d2d4d4", edgecolor="#53585a", linewidth=0.65)
    insert_style = dict(
        facecolor="#e4f0f1", edgecolor="#20576b", linewidth=0.8, hatch="////"
    )

    for ax, xlim, ylim in [(full, 19.0, 14.0), (zoom, zoom_x, zoom_y)]:
        for z in bodies:
            ax.fill(z.real, z.imag, **shared_style)
        ax.fill(insert.real, insert.imag, **insert_style)
        ax.set(xlim=(-xlim, xlim), ylim=(-ylim, ylim), aspect="equal")
        ax.axis("off")
    full.add_patch(
        Rectangle(
            (-zoom_x, -zoom_y),
            2 * zoom_x,
            2 * zoom_y,
            facecolor="none",
            edgecolor="#202425",
            linewidth=0.8,
            linestyle=(0, (3, 2)),
        )
    )
    zoom.add_patch(
        Rectangle(
            (-zoom_x, -zoom_y),
            2 * zoom_x,
            2 * zoom_y,
            facecolor="none",
            edgecolor="#53585a",
            linewidth=0.65,
            clip_on=False,
        )
    )
    direction = np.exp(1j * record["x"][-1])
    start = 13.3 + 13.0j
    end = start + 4.5 * direction
    full.annotate(
        "",
        (end.real, end.imag),
        (start.real, start.imag),
        arrowprops=dict(
            arrowstyle="-|>", color="#202425", lw=0.95, shrinkA=0, shrinkB=0
        ),
    )
    full.text(start.real + 0.8, start.imag - 0.4, r"$d$", va="center")

    # All coordinates, including the lengths of the scale bars, are in wavelengths.
    for ax, x, y, length, label in [
        (full, -17.1, -12.0, 5.0, r"$5\lambda$"),
        (zoom, -2.05, -1.17, 0.5, r"$0.5\lambda$"),
    ]:
        ax.plot([x, x + length], [y, y], color="#202425", lw=1.3, solid_capstyle="butt")
        ax.annotate(
            label,
            (x + length / 2, y),
            (0, 2),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=9,
        )

    full.set_title("Full geometry", fontsize=10, pad=2)
    zoom.set_title("Central detail", fontsize=10, pad=2)
    fig.legend(
        [Patch(**shared_style), Patch(**insert_style)],
        ["Material in both obstacles", "Added oval"],
        loc="lower center",
        bbox_to_anchor=(0.5, 0.002),
        ncol=2,
        frameon=False,
        fontsize=9.5,
        borderaxespad=0,
        columnspacing=2,
        handlelength=1.5,
    )
    fig.savefig(output, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--output", type=Path, default=PDF, help="figure output path")
    parser.add_argument(
        "--verify",
        type=int,
        nargs="+",
        metavar="N",
        help="run forward checks at N nodes per surrounding component",
    )
    parser.add_argument(
        "--adapt",
        action="store_true",
        help="use the alternative boundary parametrization for verification",
    )
    args = parser.parse_args()
    if args.verify:
        if min(args.verify) < 1:
            parser.error("verification node counts must be positive")
        verify(args.verify, args.adapt)
    elif args.adapt:
        parser.error("--adapt requires --verify")
    else:
        draw(args.output)


if __name__ == "__main__":
    main()
