"""Tune the two splitting entries of a planar Dirichlet doublet without symmetry."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import linalg, optimize, special
from counterexample_combined_layer_check import Boundary, Scattering, grid
from counterexample_product_gap_control import Fit, native_boundaries


def support_wall(theta, ripple, cosine, sine):
    phase = 4 * theta + np.pi / 4
    h = (
        1
        + ripple * (np.cos(3 * theta) + 0.7 * np.cos(phase))
        + cosine * np.cos(2 * theta)
        + sine * np.sin(2 * theta)
    )
    slope = (
        ripple * (-3 * np.sin(3 * theta) - 2.8 * np.sin(phase))
        - 2 * cosine * np.sin(2 * theta)
        + 2 * sine * np.cos(2 * theta)
    )
    return (h + 1j * slope) * np.exp(1j * theta)


def reduced_trace(
    parameters, ripple, degree, samples, heldout=False, wall=support_wall
):
    k, a, b = parameters
    theta = grid(samples, 0.271 if heldout else 0.127)
    z = wall(theta, ripple, a, b)
    orders = np.r_[0, np.arange(1, degree + 1), np.arange(1, degree + 1)]
    normal = np.exp(1j * theta[:, None] * np.arange(1, degree + 1))
    physical = np.exp(1j * np.angle(z)[:, None] * np.arange(1, degree + 1))

    def real_basis(q):
        return np.column_stack((np.ones(samples), q.real, q.imag))

    factors = np.exp(orders * np.log(k / 2) - special.gammaln(orders + 1))
    values = real_basis(physical) * special.jv(orders, k * abs(z[:, None])) / factors
    matrix = real_basis(normal).T @ values / samples
    dipoles = [1, degree + 1]
    keep = np.ones(len(orders), dtype=bool)
    keep[dipoles] = False
    coeff = np.zeros((len(orders), 2))
    coeff[dipoles] = np.eye(2)
    coeff[keep] = linalg.solve(
        matrix[np.ix_(keep, keep)], -matrix[np.ix_(keep, dipoles)]
    )
    return values @ coeff if heldout else (matrix @ coeff)[dipoles].ravel()


def tune(ripple, degree):
    answer = optimize.least_squares(
        reduced_trace,
        [3.8317, 0, 0],
        args=(ripple, degree, 768),
        xtol=2e-14,
        ftol=2e-14,
        gtol=2e-14,
    )
    k, a, b = answer.x
    # h+h'' is the radius of curvature of this support function.
    curvature_lower = 1 - 18.5 * abs(ripple) - 3 * (abs(a) + abs(b))
    assert answer.success and curvature_lower > 0
    defect = reduced_trace(answer.x, ripple, degree, 1733, True)
    return answer.x, float(np.max(abs(defect))), curvature_lower


def compare(record, parameters, ripple, nodes, orientation, profile=support_wall):
    k, a, b = parameters
    physical_k = record["k"]
    scale = k / physical_k
    incident = record["x"][-1]
    bodies = native_boundaries(record, nodes, 0.397, balanced=True)
    base = Scattering(bodies, physical_k, incident)

    def wall(t):
        return scale * profile(t, ripple, a, b) * np.exp(1j * orientation)

    z = wall(grid(1009, 0.271))
    total = base.total(z)
    guard = base.total(1.84 / physical_k * np.exp(1j * grid(1009, 0.415)))

    def rms(x):
        return float(np.sqrt(np.mean(abs(x) ** 2)))

    central = Boundary(wall(grid(520, 0.183)))
    data = np.r_[
        np.zeros(sum(len(b.points) for b in bodies)), -base.total(central.points)
    ]
    enlarged = Scattering(bodies + [central], physical_k, incident, data)
    obs = grid(1321, 0.319)
    far = base.far(obs)
    change = enlarged.far(obs, enlarged.difference_densities)
    crosscheck = float(max(abs(change - (enlarged.far(obs) - far))))
    return dict(
        nodes=nodes,
        scale=scale,
        incidence=incident,
        orientation=orientation,
        wall_rms=rms(total),
        interior_rms=rms(guard),
        wall_over_interior=rms(total) / rms(guard),
        relative_far_rms=rms(change) / rms(far),
        far_difference_crosscheck=crosscheck,
    )


def fit_surroundings(record, parameters, ripple, nodes, steps, orientation):
    k, a, b = parameters
    model = Fit(nodes, record["degree"], 0.249, record["k"], True, angles=151)
    theta = grid(model.nt, 0.349)
    model.samples[: model.nt] = (
        (k / record["k"]) * support_wall(theta, ripple, a, b) * np.exp(1j * orientation)
    )
    ub = np.r_[np.full(model.width, 0.75), 0.4, 0.085, 0.32, 2 * np.pi]
    lb = -ub
    lb[-2] = -0.12
    result = optimize.least_squares(
        model.evaluate,
        np.array(record["x"]),
        jac=lambda x: model.plane(x, True),
        bounds=(lb, ub),
        max_nfev=steps,
    )
    output = {key: record[key] for key in ("k", "inner", "degree")}
    output.update(
        x=result.x.tolist(),
        training_nodes=nodes,
        training=model.metrics(result.x),
        insert_ripple=ripple,
        insert_orientation=orientation,
    )
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ripple", type=float, default=0.01)
    p.add_argument("--degree", nargs="+", type=int, default=[12, 20, 30, 42])
    p.add_argument("--nodes", nargs="*", type=int, default=[])
    p.add_argument("--orientation", type=float, default=0.0)
    p.add_argument(
        "--record",
        type=Path,
        default=Path(__file__).with_name(
            "counterexample_product_gap_control_unfiltered.json"
        ),
    )
    p.add_argument(
        "--fit",
        type=Path,
        help="write the native parameters from a fixed-insert shape optimization",
    )
    p.add_argument("--steps", type=int, default=28)
    p.add_argument("--design-nodes", type=int, default=568)
    args = p.parse_args()
    for degree in args.degree:
        pars, defect, curvature = tune(args.ripple, degree)
        print(
            degree,
            pars.tolist(),
            "held-out basis trace max",
            defect,
            "curvature radius lower",
            curvature,
            flush=True,
        )
    record = json.loads(args.record.read_text())
    if args.fit:
        record = fit_surroundings(
            record, pars, args.ripple, args.design_nodes, args.steps, args.orientation
        )
        args.fit.write_text(json.dumps(record, indent=2) + "\n")
        print("training", record["training"], flush=True)
    for nodes in args.nodes:
        print(compare(record, pars, args.ripple, nodes, args.orientation), flush=True)
