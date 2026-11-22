"""Deterministic midpoint check of the chamber limit in conformal-pressure.md."""

import numpy as np


def pressure_deficit(theta, gap, radial_count, angular_count):
    a = 1.0 - gap
    eta = theta * (1.0 - a**2)
    boundary = np.exp(2j * np.pi * np.arange(262144) / 262144)
    scale = a / np.max(np.abs(boundary - eta / (boundary - a)))
    angles = 2.0 * np.pi * (np.arange(angular_count) + 0.5) / angular_count
    unit_vectors = np.exp(1j * angles)
    total = 0.0
    for index in range(radial_count):
        radius = np.sqrt((index + 0.5) / radial_count)
        target = radius * unit_vectors / scale
        difference = np.sqrt((target - a) ** 2 + 4.0 * eta)
        root_plus = (target + a + difference) / 2.0
        root_minus = (target + a - difference) / 2.0
        inverse = np.where(abs(root_plus) > abs(root_minus), root_plus, root_minus)
        exterior = inverse[abs(inverse) > 1.0]
        offset = exterior - a
        deficit = np.real(2 * exterior * eta / (offset * (offset**2 + eta)))
        total += np.sum(np.maximum(0.0, deficit))
    return np.pi * gap * total / (radial_count * angular_count)


if __name__ == "__main__":
    theta = 0.4
    for gap in (0.1, 0.03, 0.01, 0.003, 0.001):
        values = [pressure_deficit(theta, gap, n, 2 * n) for n in (250, 500)]
        print(f"gap {gap:g}, scaled deficits {values[0]:.6f}, {values[1]:.6f}")
    print(f"analytic limit {np.pi * theta**2:.6f}")
