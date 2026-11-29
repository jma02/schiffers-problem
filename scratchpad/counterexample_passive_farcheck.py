"""Far fields with and without the radially relaxed insertion in the point model."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import interpolate, linalg
from counterexample_peripheral_passive_satellites import Background, SEED
from counterexample_combined_layer_check import Boundary, grid
from counterexample_passive_satellite_moments import MomentCheck


def far(bg, beta, t):
    w = linalg.solve(np.eye(len(beta)) + beta[:, None] * bg.H, -beta * bg.u)
    density = bg.density @ np.r_[1, w]
    start = 0
    direction = np.exp(-1j * t[:, None])
    out = (0.25j * np.exp(-1j * bg.k * (direction * bg.sites).real)) @ w
    for b in bg.curves:
        n = len(b.points)
        phase = np.exp(-1j * bg.k * (direction * b.points).real)
        factor = -1j * bg.k * (1 + (direction * b.normal).real)
        out += 0.25j * (phase * factor) @ (b.weight * density[start : start + n])
        start += n
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("--record")
    parser.add_argument("--nodes", type=int, default=72)
    parser.add_argument("--central", nargs="+", type=int, default=[512, 768, 1024])
    parser.add_argument("--mode", default="s")
    parser.add_argument("--angles", type=int, default=4096)
    parser.add_argument("--save-wall")
    args = parser.parse_args()
    data = json.loads(Path(args.input).read_text())
    path = (
        Path(args.record)
        if args.record
        else SEED.with_name(data.get("owner", SEED.name))
    )
    record = json.loads(path.read_text())[0]
    row = next(r for r in data["results"] if r["mode"] == args.mode)
    b = np.array(row["beta"])
    sites = np.array(data["positions"]) @ np.array([1, 1j])
    sel = b > 1e-14
    b = b[sel]
    sites = sites[sel]
    bg = Background(record, sites, args.nodes, 0.408)
    test = MomentCheck(bg, args.angles, 0.0, args.mode)
    test.evaluate(b, False)
    theta = grid(722, 0.327)
    old = far(bg, b, theta)
    print("held out", test.metrics, flush=True)
    delta = test.radial_shift
    if args.save_wall:
        np.savez_compressed(
            args.save_wall, angle=test.t, kr=abs(bg.insert(test.t)) * bg.k + delta
        )
    spline = interpolate.CubicSpline(
        np.r_[test.t, 2 * np.pi], np.r_[delta, delta[0]], bc_type="periodic"
    )
    native_weights = linalg.solve(np.eye(len(b)) + b[:, None] * bg.H, -b * bg.u)
    for n in args.central:
        t = grid(n, 0.317)
        if "wall_correction" in data:
            coeff = np.array(data["wall_correction"])
            deg = (len(coeff) - 1) // 2
            phase = t[:, None] * np.arange(1, deg + 1)
            displacement = (
                coeff[0]
                + np.cos(phase) @ coeff[1 : 1 + deg]
                + np.sin(phase) @ coeff[deg + 1 :]
            )
        else:
            displacement = spline(t)
        z = bg.insert(t) + displacement / bg.k * np.exp(1j * t)
        # Solve for the field difference using its small physical insertion trace.
        # All original owner boundaries have homogeneous correction data.
        u, g = bg.field(z)
        forcing = np.r_[
            np.zeros(sum(len(c.points) for c in bg.curves)), u + g @ native_weights
        ]
        augmented = Background(
            record, sites, args.nodes, 0.408, [Boundary(z)], first_data=forcing
        )
        correction = far(augmented, b, theta)
        print(
            "central nodes, relative far gap",
            n,
            np.linalg.norm(correction) / np.linalg.norm(old),
            flush=True,
        )


if __name__ == "__main__":
    main()
