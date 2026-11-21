"""Direct spherical quadrature checks for bilinear rigid-motion shell fluxes."""

import math
import numpy as np


def radial_pair(arg):
    j0 = np.sin(arg) / arg
    j1 = (j0 - np.cos(arg)) / arg
    y0 = -np.cos(arg) / arg
    y1 = (y0 - np.sin(arg)) / arg
    return j0, j1, j0 + 1j * y0, j1 + 1j * y1


def field_at(x, k, c0, c1, dipole=1, with_plane=False):
    r = np.linalg.norm(x, axis=1)
    unit = x / r[:, None]
    cos_theta = unit[:, 2]
    j0, j1, h0, h1 = radial_pair(k * r)
    radial0 = h0 + c0 * j0
    radial1 = h1 + c1 * j1
    derivative0 = -k * (h1 + c0 * j1)
    derivative1 = k * (h0 + c1 * j0) - 2 * radial1 / r
    values = radial0 + dipole * radial1 * cos_theta
    grad = (derivative0 + dipole * derivative1 * cos_theta)[:, None] * unit
    angular_grad = (-cos_theta[:, None] * unit).copy()
    angular_grad[:, 2] += 1
    grad += (dipole * radial1 / r)[:, None] * angular_grad
    if with_plane:
        plane = np.exp(1j * k * x[:, 2])
        values += plane
        grad[:, 2] += 1j * k * plane
    return values, grad


def sphere_grid(count=36):
    u, weights = np.polynomial.legendre.leggauss(count)
    azimuth = 2 * math.pi * np.arange(2 * count) / (2 * count)
    unit = []
    areas = []
    for z, weight in zip(u, weights):
        radius = np.sqrt(1 - z * z)
        unit.extend(zip(radius * np.cos(azimuth), radius * np.sin(azimuth), np.full_like(azimuth, z)))
        areas.extend([weight * math.pi / count] * (2 * count))
    return np.array(unit), np.array(areas)


def flux(unit, weights, radius, k, angle, translation, c0, c1, dipole=1, with_plane=False):
    rot = np.array([
        [np.cos(angle), 0, np.sin(angle)],
        [0, 1, 0],
        [-np.sin(angle), 0, np.cos(angle)],
    ])
    first, grad_first = field_at(radius * unit, k, c0, c1, dipole, with_plane)
    normals_second = unit @ rot.T
    second, grad_second = field_at(
        radius * normals_second + translation, k, c0, c1, dipole, with_plane
    )
    pairing = first * np.sum(grad_second * normals_second, axis=1)
    pairing -= second * np.sum(grad_first * unit, axis=1)
    return radius**2 * weights.dot(pairing)


def main():
    unit, weights = sphere_grid()
    radius, k = 1.8, 1.7
    a = np.array([0.12, -0.04, 0.08])
    c0, c1 = complex(0.25, 0.9), complex(-0.5, -0.1)
    same = flux(unit, weights, radius, k, 0.3, a, c0, c0)
    different_rotation = flux(unit, weights, radius, k, 0.3, np.zeros(3), c0, c1)
    step = 1e-4
    vel = np.array([0.0, 0.0, step])
    derivative = (
        flux(unit, weights, radius, k, 0, vel, c0, c1)
        - flux(unit, weights, radius, k, 0, -vel, c0, c1)
    ) / (2 * step)
    reference = 8 * math.pi * 1j * (c0 - c1) / 3
    assert abs(same) < 1e-11 and abs(different_rotation) < 1e-11
    assert abs(derivative - reference) < 1e-7
    print("common ratio flux:", abs(same))
    print("different ratios, pure rotation flux:", abs(different_rotation))
    print("translation derivative error:", abs(derivative - reference))

    angle = 0.4
    measured = flux(unit, weights, radius, k, angle, a, 0, 0, dipole=1j, with_plane=True)
    far = (-1j + 1j * math.cos(angle)) / k
    rotated_direction = np.array([math.sin(angle), 0, math.cos(angle)])
    predicted = 4 * math.pi * far * (
        np.exp(1j * k * a[2]) - np.exp(-1j * k * rotated_direction.dot(a))
    )
    assert abs(measured - predicted) < 1e-11
    print("rigid motion error at identically zero backscatter:", abs(measured - predicted))


if __name__ == "__main__":
    main()
