"""Deterministic checks of the complex projection ellipse and Helmholtz error identity."""

from math import cos, pi, sin

import numpy as np


def operator_norm(matrix):
    return np.linalg.norm(matrix, ord=2)


def main():
    identity = np.eye(4, dtype=complex)
    outer_projection = np.diag([1, 0, 0, 0])
    collar = identity - outer_projection
    remainder = 0.018 * np.array(
        [[1j, 2, -1, 0], [-1j, 1, 1 + 2j, 2],
         [1, 0, -1j, 1], [2j, -2, 1, 1j]], dtype=complex
    )
    helmholtz = identity + remainder
    primal = np.array([2 - 1j, 1 + 1j, 2j, 3])
    adjoint = np.array([1, 1j, 2, 2 - 1j])
    load = helmholtz @ primal
    x = collar @ primal
    y = collar @ adjoint
    focus = np.vdot(y, x)
    major_diameter = np.linalg.norm(x) * np.linalg.norm(y)
    delta = operator_norm(collar @ remainder)
    reference_norm = operator_norm(np.linalg.inv(helmholtz))
    uniform_norm = reference_norm / (1 - delta * reference_norm)
    relative_bound = delta * (1 + uniform_norm * operator_norm(remainder @ collar))
    worst_relative = 0.0
    max_focal_sum = 0.0
    checked = 0

    for j in range(1, 14):
        for m in range(17):
            a, b = (pi * j / 14, 2 * pi * m / 17)
            vector = np.array([0, sin(a) * cos(b), 1j * sin(a) * sin(b), cos(a)])
            lost = np.outer(vector, vector.conjugate())
            unknown = identity - lost
            intervening = np.linalg.solve(identity + unknown @ remainder, unknown @ load)
            observation = np.vdot(adjoint, helmholtz @ (intervening - primal))
            center_value = np.vdot(y, lost @ x)
            expected_residual = np.vdot(lost @ y, remainder @ (intervening - primal))
            residual = observation + center_value
            assert abs(residual - expected_residual) < 2e-14
            denominator = np.linalg.norm(lost @ x) * np.linalg.norm(lost @ y)
            if denominator > 1e-10:
                worst_relative = max(worst_relative, abs(residual) / denominator)
            focal_sum = abs(center_value) + abs(center_value - focus)
            max_focal_sum = max(max_focal_sum, focal_sum)
            assert focal_sum <= major_diameter + 2e-14
            assert abs(residual) <= relative_bound * denominator + 2e-14
            checked += 1

    print(f"{checked} projections; maximum relative error {worst_relative:.9f}")
    print(f"Certified relative bound {relative_bound:.9f}")
    print(f"Largest focal sum {max_focal_sum:.9f}; major diameter {major_diameter:.9f}")


if __name__ == "__main__":
    main()
