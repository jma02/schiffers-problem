"""Planar one-wave Dirichlet disk-array check for a satellite disappearing into a large disk."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np

from soft_singular_library_test import hankel, j


def angles(count, shift=0.5):
    return np.pi * (np.arange(count) + shift) / count


def wall_points(center, radius, theta):
    return center + radius * np.exp(1j * theta)


def basis(points, center, radius, stop, k):
    delta = points - center
    distances = np.abs(delta)
    theta = np.angle(delta)
    columns = []
    for mode in range(stop + 1):
        on_wall = hankel(mode, k * radius)
        radial = np.array([hankel(mode, k * distance) / on_wall for distance in distances])
        columns.append(radial * np.cos(mode * theta))
    return np.stack(columns, axis=1)


def operator(points, disks, k):
    return np.concatenate([basis(points, *disk, k) for disk in disks], axis=1)


def far(points, disks, coefficients, k):
    result = np.zeros(len(points), dtype=complex)
    offset = 0
    for center, radius, stop in disks:
        angular = np.zeros(len(points), dtype=complex)
        for mode in range(stop + 1):
            angular += (coefficients[offset + mode] * (-1j)**mode
                        * np.cos(mode * points) / hankel(mode, k * radius))
        result += np.exp(-1j * k * center * np.cos(points)) * angular
        offset += stop + 1
    return result


def run(p, k=1.3, main_order=90, satellite_order=16):
    radius = 0.8 * p * (1 - p)
    disks = [(0.0, 1.0, main_order), (1 + (2 + p) * radius, radius, satellite_order)]
    sample = np.concatenate([
        wall_points(center, a, angles(2 * stop + 7)) for center, a, stop in disks
    ])
    matrix = operator(sample, disks, k)
    coefficients, _, _, _ = np.linalg.lstsq(matrix, -np.exp(1j * k * sample.real), rcond=None)
    test = np.concatenate([
        wall_points(center, a, angles(3 * stop + 17, 0.23)) for center, a, stop in disks
    ])
    trace_error = np.max(np.abs(np.exp(1j * k * test.real) + operator(test, disks, k) @ coefficients))
    observation = angles(361)
    main_coefficients = np.array([
        -(1 if mode == 0 else 2) * 1j**mode * j(mode, k) for mode in range(main_order + 1)
    ])
    reference = far(observation, disks[:1], main_coefficients, k)
    difference = np.linalg.norm(far(observation, disks, coefficients, k) - reference)
    return radius, trace_error, difference / np.linalg.norm(reference)


if __name__ == "__main__":
    for parameter in [0.5, 0.25, 0.125, 0.0625, 0.03125]:
        radius, trace_error, relative_difference = run(parameter)
        print(f"p={parameter:7.5f}   r={radius:.8f}   off-grid trace={trace_error:.3g}   "
              f"relative far difference={relative_difference:.8g}")
