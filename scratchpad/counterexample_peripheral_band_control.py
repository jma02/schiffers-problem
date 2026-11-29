"""Continue a physical single-plane-wave scattering field to a finite current-band null.

The native solids are independently deformed radial graphs. The single-layer
shape derivative and Kress quadrature are implemented in the companion modules.
"""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.linalg import svd
import counterexample_peripheral_shapes as p
from counterexample_peripheral_single_layer import LayerShape
from counterexample_peripheral_mode_null import Constraints


def solve(args):
    record = json.loads(args.input.read_text())[args.index]
    p.configure("thirteen")
    p.LIMIT = args.limit
    degree = max(record["degree"], args.degree)
    wall = np.array(record["wall"])
    owner = np.array(record["outer"])
    owner = np.pad(owner, ((0, 0), (0, 2 * degree + 1 - owner.shape[1])))
    if record["limit"] != p.LIMIT:
        t = p.grid(1000, 0)
        basis = p.polar_basis(t, degree)
        old = record["limit"]
        displacement = old * np.tanh(owner @ basis.T / old)
        owner = np.linalg.lstsq(
            basis, (p.LIMIT * np.arctanh(displacement / p.LIMIT)).T, rcond=None
        )[0].T
    model = LayerShape(
        degree, args.nodes, 56, owner_offset=0.371, local_aux=args.local_aux
    )
    controls = Constraints(model, wall, args.modes, weighted=not args.unweighted)
    x = np.r_[owner.ravel(), wall]
    if "mode_guard" in record:
        pair = np.array(record["mode_guard"])
        model.reference_guard = pair[0] + 1j * pair[1]
        model.last = None
        x = model.unload(x)
    controls.evaluate(x)
    origin = controls.F.copy()
    label = np.r_[
        [-1] * 4, [mode for mode in args.modes for _ in range(1 if mode == 0 else 2)]
    ]
    tolerance = np.where(label >= args.tail_from, args.tail_tolerance, args.tolerance)
    fraction = 0.0
    increment = args.initial_step
    accepted = x.copy()
    outer = len(owner.ravel())
    guard = model.reference_guard
    condition = float("nan")
    while fraction < 1.0 and increment > 1e-6:
        next_fraction = min(1.0, fraction + increment)
        target = origin * (1 - next_fraction)
        x = accepted.copy()
        last = np.inf
        for attempt in range(12):
            controls.evaluate(x)
            residual = controls.F - target
            if attempt >= args.min_steps and max(abs(residual) / tolerance) < 1:
                break
            J = controls.J
            scales = np.linalg.norm(J, axis=1)
            U, S, V = svd(J / scales[:, None], full_matrices=False)
            step = -(V.T @ ((U.T @ (residual / scales)) / S))
            condition = S[-1] / S[0]
            length = max(abs(step))
            if length > 0.045 or length > 1.07 * last:
                break
            trial = x.copy()
            trial[:outer] += step
            if max(abs(trial[:outer])) > args.coefficient_limit:
                break
            x = trial
            last = length
        controls.evaluate(x)
        if max(abs(controls.F - target) / tolerance) >= 1:
            increment *= 0.4
            continue
        fraction = next_fraction
        accepted = x.copy()
        increment = min(0.18, increment * (1.55 if attempt < 5 else 1.15))
        fitted = np.linalg.lstsq(
            p.wall_basis(controls.t, 18), controls.kr - p.FIRST_DIPOLE, rcond=None
        )[0]
        saved = {
            "family": "thirteen",
            "limit": p.LIMIT,
            "degree": degree,
            "outer": x[:outer].reshape(p.COUNT, -1).tolist(),
            "wall": fitted.tolist(),
            "mode_guard": [guard.real.tolist(), guard.imag.tolist()],
            "path_tau": fraction,
        }
        args.output.write_text(json.dumps([saved], indent=2) + "\n")
        print(
            "fraction, maximum target moment, signed RMS, reciprocal condition, interior field test",
            fraction,
            max(abs(controls.F[4:])),
            np.mean(controls.perp**2) ** 0.5,
            condition,
            model.wallpoint_error,
            flush=True,
        )
    return fraction


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--input", type=Path, required=True)
    cli.add_argument("--output", type=Path, required=True)
    cli.add_argument("--index", type=int, default=0)
    cli.add_argument("--nodes", type=int, default=112)
    cli.add_argument("--degree", type=int, default=8)
    cli.add_argument("--limit", type=float, default=0.20)
    cli.add_argument("--coefficient-limit", type=float, default=0.70)
    cli.add_argument("--initial-step", type=float, default=0.05)
    cli.add_argument("--min-steps", type=int, default=0)
    cli.add_argument(
        "--local-aux",
        action="store_true",
        help="use two temporary point loads between the free wall and the peripheral solids",
    )
    cli.add_argument("--tail-from", type=int, default=1000)
    cli.add_argument("--tail-tolerance", type=float, default=1e-13)
    cli.add_argument("--tolerance", type=float, default=7e-11)
    cli.add_argument("--unweighted", action="store_true")
    cli.add_argument("--modes", type=int, nargs="+", default=list(range(1, 14)))
    achieved = solve(cli.parse_args())
    print("terminal fraction", achieved, flush=True)
