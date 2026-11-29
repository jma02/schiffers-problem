"""A symmetry-free double eigenvalue with a nonvanishing complex curvature radius."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import optimize
from counterexample_asymmetric_resonant_insert import compare, reduced_trace
from counterexample_combined_layer_check import grid


def curvature_coefficients(ripple, a, b, c, d):
    theta = grid(512)
    exponent = (
        c * np.cos(theta)
        + d * np.sin(theta)
        - 3 * (a * np.cos(2 * theta) + b * np.sin(2 * theta))
        - ripple * (8 * np.cos(3 * theta) + 10.5 * np.cos(4 * theta + np.pi / 4))
    )
    return np.fft.fft(np.exp(exponent)) / len(theta)


def profile_from_spectrum(theta, spectrum):
    # With h_{±1}=0, (h+ih') times t has coefficients rho_m/(1+m).
    orders = np.arange(-45, 46)
    keep = abs(orders) != 1
    m = orders[keep]
    return np.exp(1j * theta[:, None] * (m + 1)) @ (
        spectrum[m % len(spectrum)] / (1 + m)
    )


def tune(ripple, degree, start=None):
    def defect(parameters, heldout=False):
        k, a, b, c, d = parameters
        coefficients = curvature_coefficients(ripple, a, b, c, d)

        def profile(theta, *_):
            return profile_from_spectrum(theta, coefficients)

        values = reduced_trace(
            (k, a, b), ripple, degree, 1717 if heldout else 640, heldout, profile
        )
        if heldout:
            return max(np.max(abs(values)), abs(coefficients[1]))
        return np.r_[values, coefficients[1].real, coefficients[1].imag]

    ans = optimize.least_squares(
        defect,
        [3.82, 0, 0, 0, 0] if start is None else start,
        ftol=1e-14,
        xtol=1e-14,
        gtol=1e-14,
    )
    assert ans.success
    return ans.x, defect(ans.x, True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ripple", type=float, default=0.01)
    p.add_argument("--degree", type=int, nargs="+", default=[18, 30, 42])
    p.add_argument("--nodes", type=int, nargs="*", default=[])
    p.add_argument("--orientation", type=float, default=0.7320740137339941)
    p.add_argument(
        "--record",
        type=Path,
        default=Path(__file__).with_name(
            "counterexample_asymmetric_native_choice.json"
        ),
    )
    args = p.parse_args()
    parameters = None
    for degree in args.degree:
        parameters, defect = tune(args.ripple, degree, parameters)
        print(
            "degree, parameters k a b c d, held-out max",
            degree,
            parameters.tolist(),
            defect,
            flush=True,
        )
    k, a, b, c, d = parameters
    rho = curvature_coefficients(args.ripple, a, b, c, d)

    def physical_wall(theta, *unused):
        return profile_from_spectrum(theta, rho)

    record = json.loads(args.record.read_text())
    for n in args.nodes:
        print(
            compare(
                record, parameters[:3], args.ripple, n, args.orientation, physical_wall
            ),
            flush=True,
        )
