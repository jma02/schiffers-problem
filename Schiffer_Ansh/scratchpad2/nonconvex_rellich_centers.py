"""Explore the measured Rellich matrix on a smooth nonsymmetric sound-soft spike."""
import argparse
import ctypes
import os

import numpy as np


SHARPNESS = 25


def shape(theta):
    spike = 1.50 * np.exp(SHARPNESS * (np.cos(theta) - 1))
    radius = 1 + spike + 0.055 * np.sin(2 * theta) + 0.03 * np.cos(3 * theta + 0.4)
    derivative = -SHARPNESS * np.sin(theta) * spike + 0.11 * np.cos(2 * theta) - 0.09 * np.sin(3 * theta + 0.4)
    second = (SHARPNESS**2 * np.sin(theta) ** 2 - SHARPNESS * np.cos(theta)) * spike
    second -= 0.22 * np.sin(2 * theta) + 0.27 * np.cos(3 * theta + 0.4)
    phase = np.exp(1j * theta)
    position = radius * phase
    tangent = (derivative + 1j * radius) * phase
    return position, tangent, radius**2 + 2 * derivative**2 - radius * second


def hankel(argument, order):
    library = ctypes.CDLL("ucrtbase.dll" if os.name == "nt" else "libm.so.6")
    result = np.zeros(argument.shape, dtype=complex)
    for part, weight in (("j", 1), ("y", 1j)):
        prefix = "_" if os.name == "nt" else ""
        native = getattr(library, f"{prefix}{part}{order}")
        native.argtypes = [ctypes.c_double]
        native.restype = ctypes.c_double
        elements = np.fromiter((native(t) for t in argument.flat), float, argument.size)
        result += weight * elements.reshape(argument.shape)
    return result


def solve(number, frequency, source_ratio, headings):
    # The positive radial function ensures all these outgoing sources are buried.
    angles = 2 * np.pi * np.arange(number) / number
    sources = source_ratio * shape(angles)[0]
    wall = shape(2 * np.pi * (np.arange(2 * number) + 0.5) / (2 * number))[0]
    basis = hankel(frequency * abs(wall[:, None] - sources), 0)
    dirs = np.exp(1j * np.radians(headings))
    incident = np.exp(1j * frequency * (wall[:, None] * dirs.conj()).real)
    coefficients = np.linalg.lstsq(basis, -incident, rcond=1.e-14)[0]

    angles = 2 * np.pi * (np.arange(8 * number) + 0.31) / (8 * number)
    wall, tangent, curvature_numerator = shape(angles)
    normal = -1j * tangent / abs(tangent)
    displacement = wall[:, None] - sources
    distance = abs(displacement)
    incident = np.exp(1j * frequency * (wall[:, None] * dirs.conj()).real)
    trace = incident + hankel(frequency * distance, 0) @ coefficients
    radial_derivative = -frequency * hankel(frequency * distance, 1)
    radial_derivative /= distance
    gx = 1j * frequency * dirs.real * incident + (displacement.real * radial_derivative) @ coefficients
    gy = 1j * frequency * dirs.imag * incident + (displacement.imag * radial_derivative) @ coefficients
    conormal = normal.real[:, None] * gx + normal.imag[:, None] * gy
    tangent_residual = np.abs(tangent.real[:, None] * gx + tangent.imag[:, None] * gy) / abs(tangent)[:, None]
    dw = 2 * np.pi / len(wall) * abs(tangent)
    for index, heading in enumerate(headings):
        basis_q = np.stack((conormal[:, index].real, conormal[:, index].imag))
        base = (basis_q * (dw * (wall * normal.conj()).real)) @ basis_q.T
        x_force = (basis_q * (dw * normal.real)) @ basis_q.T
        y_force = (basis_q * (dw * normal.imag)) @ basis_q.T
        matrices = base - wall.real[:, None, None] * x_force - wall.imag[:, None, None] * y_force
        values = np.linalg.eigvalsh(matrices)[:, 0]
        worst = np.argmin(values)
        sample = base - 2.4 * x_force
        print(f"k={frequency:g} d={heading:.2f} N={number} interior-cut={np.linalg.eigvalsh(sample)[0]:.7g} "
              f"minimum={values[worst]:.7g} at {wall[worst]:.6f} "
              f"trace={max(abs(trace[:, index])):.4g} tangent={max(tangent_residual[:, index]):.4g} "
              f"curvature numerator min={min(curvature_numerator):.5g}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--sources", type=int, default=120)
    parser.add_argument("--ratio", type=float, default=0.84)
    parser.add_argument("--frequency", type=float, nargs="+", default=[6])
    parser.add_argument("--heading", type=float, nargs="+", default=[180])
    args = parser.parse_args()
    for k in args.frequency:
        solve(args.sources, k, args.ratio, args.heading)
