"""Planar sound-soft scattering by the opening figure's obstacle at k=1."""

from functools import cache

import numpy as np
from scipy.linalg import lstsq
from scipy.spatial.distance import cdist
from scipy.special import hankel1, jv


def setup_boundary(angles):
    """Return (x, y) on the obstacle wall at the given parameters in radians."""
    angles = np.asarray(angles)
    radius = 0.38 * (1 + 0.20 * np.cos(3 * angles + 0.3) + 0.12 * np.sin(2 * angles))
    return radius * np.cos(angles), 0.86 * radius * np.sin(angles)


def _angles(count, shift):
    return 2 * np.pi * (np.arange(count) + shift) / count


def _green(receivers, sources):
    return 0.25j * hankel1(0, cdist(receivers, sources))


def _solve(boundary, count, scale, source_shift, wall_shift):
    # Radial contraction of this star-shaped wall puts every source in the solid.
    sources = scale * np.column_stack(boundary(_angles(count, source_shift)))
    wall = np.column_stack(boundary(_angles(2 * count, wall_shift)))
    weights = lstsq(_green(wall, sources), -np.exp(1j * wall[:, 0]), cond=1e-13)[0]
    return sources, weights


@cache
def _setup_solution():
    return _solve(setup_boundary, 200, 0.82, 0.05, 0.12)


def _far_field(angles, sources, weights):
    directions = np.stack((np.cos(angles), np.sin(angles)), axis=-1)
    # Leading coefficient of (i/4) H_0^(1)(|r theta - source|).
    factor = np.exp(0.25j * np.pi) / np.sqrt(8 * np.pi)
    return factor * (np.exp(-1j * (directions @ sources.T)) @ weights)


def setup_pattern(angles):
    """Return F(theta) for incident exp(i*x) and the supplied angles in radians."""
    return _far_field(angles, *_setup_solution())


def _wall_residual(boundary, sources, weights):
    wall = np.column_stack(boundary(_angles(997, 0.537)))
    return np.max(np.abs(np.exp(1j * wall[:, 0]) + _green(wall, sources) @ weights))


def main():
    angles = np.linspace(0, 2 * np.pi, 721)
    solution = _setup_solution()
    pattern = setup_pattern(angles)
    coarse = _solve(setup_boundary, 120, 0.78, 0.4, 0.31)
    coarse_residual = _wall_residual(setup_boundary, *coarse)
    fine_residual = _wall_residual(setup_boundary, *solution)
    refinement = np.max(np.abs(pattern - _far_field(angles, *coarse)))
    print(f"Maximum wall residual, 120 and 200 sources: {coarse_residual:.3e}, {fine_residual:.3e}")
    print(f"Maximum far-field change over 721 angles: {refinement:.3e}")
    assert fine_residual < coarse_residual < 1e-6 and fine_residual < 1e-9
    assert refinement < 1e-10

    angle = np.pi / 3
    marked = setup_pattern(angle)
    print(f"F(60 degrees) = {marked:.12f}, magnitude {abs(marked):.9f}, phase {np.angle(marked, deg=True):.6f} degrees")
    radii = np.array([10., 100., 1000.])
    receivers = np.outer(radii, [np.cos(angle), np.sin(angle)])
    sources, weights = solution
    scaled = np.sqrt(radii) * np.exp(-1j * radii) * (_green(receivers, sources) @ weights)
    errors = np.abs(scaled - marked)
    for radius, reading, error in zip(radii, scaled, errors):
        print(f"r={radius:g}, corrected reading {reading:.9f}, absolute error {error:.3e}")
    assert np.all(errors[1:] < 0.12 * errors[:-1]) and errors[-1] < 2e-4

    # Check the sign, angular dependence and normalization against the exact disk series.
    def disk_boundary(phi):
        return 0.45 * np.cos(phi), 0.45 * np.sin(phi)

    disk = _solve(disk_boundary, 96, 0.72, 0.28, 0.19)
    modes = np.arange(25)
    coefficients = np.where(modes == 0, 1, 2) * jv(modes, 0.45) / hankel1(modes, 0.45)
    disk_exact = (-np.sqrt(2 / np.pi) * np.exp(-0.25j * np.pi)
                  * (coefficients @ np.cos(np.outer(modes, angles))))
    disk_error = np.max(np.abs(_far_field(angles, *disk) - disk_exact))
    print(f"Maximum error against the analytic disk pattern: {disk_error:.3e}")
    assert disk_error < 1e-11


if __name__ == "__main__":
    main()
