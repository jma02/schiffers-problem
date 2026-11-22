"""Independent Helmholtz source collocation experiment on two nested smooth walls."""

import math
import numpy as np


def directions(count, offset):
    index = np.arange(count)
    z = 1 - 2 * (index + 0.5) / count
    azimuth = (index + offset) * math.pi * (3 - math.sqrt(5))
    r = np.sqrt(1 - z * z)
    return np.column_stack((r * np.cos(azimuth), r * np.sin(azimuth), z))


def base_wall(normal):
    # Inverse Gauss map for a triaxial ellipsoid plus an odd cubic support.
    axes = np.array([1.06, 0.96, 0.91])
    ell_gradient = normal * axes**2 / np.linalg.norm(normal * axes, axis=1)[:, None]
    x, y, z = normal.T
    a, b, c = 0.010, 0.008, 0.006
    cubic = a * x*x*y + b * y*y*z + c * z*z*x
    gradient = np.column_stack((
        2*a*x*y + c*z*z, a*x*x + 2*b*y*z, b*y*y + 2*c*z*x
    ))
    return ell_gradient + gradient - 2 * cubic[:, None] * normal


def wall(normal, smaller):
    points = base_wall(normal)
    if not smaller:
        return points
    angle = 0.41
    cosine, sine = math.cos(angle), math.sin(angle)
    rotation = np.array([[cosine, sine, 0], [-sine, cosine, 0], [0, 0, 1]])
    return 0.47 * (points @ rotation) + np.array([-0.15, 0.04, 0.035])


def layers(targets, sources, k):
    distance = np.linalg.norm(targets[:, None, :] - sources[None, :, :], axis=2)
    return np.exp(1j * k * distance) / (4 * np.pi * distance)


def beam(delta, axis, k, length=1):
    z = delta @ axis
    radial_squared = np.einsum("ij,ij->i", delta, delta) - z*z
    v = np.sqrt((length - 1j*z)**2 - radial_squared)
    return length * np.sinh(k*v) / (v * math.sinh(k*length))


def calculate(count, smaller, k):
    boundary = wall(directions(count, 0.0), smaller)
    center = np.array([-0.15, 0.04, 0.035]) if smaller else np.zeros(3)
    sources = center + 0.77 * (boundary - center)
    coefficients = np.linalg.solve(layers(boundary, sources, k), -np.exp(1j*k*boundary[:, 2]))
    check = wall(directions(3 * count + 1, 0.47), smaller)
    residual = layers(check, sources, k) @ coefficients + np.exp(1j*k*check[:, 2])
    d = np.array([0., 0., 1.])
    tangent = base_wall(np.array([[1., 0., 0.]]))[0]
    n = np.array([0.8, 0., -0.6])
    specular = base_wall(n[None, :])[0]
    placements = [(d, np.array([0.76, 0., 0.])), (d, tangent), (d + 1.2*n, specular)]
    outputs = [
        np.exp(-1j*k*p[2]) * (beam(sources-p, a, k) @ coefficients) / (4*np.pi)
        for a, p in placements
    ]
    return max(abs(residual)), np.array(outputs)


def main():
    for k in [8, 14]:
        print(f"k={k}")
        previous = None
        for count in [320, 500, 740]:
            outer_error, outer = calculate(count, False, k)
            inner_error, inner = calculate(count, True, k)
            gap = outer - inner
            print(f"  N={count} residual(in,out)=({inner_error:.3g},{outer_error:.3g})"
                  f"   hit/tangent/specular gaps {np.asarray(gap).round(5)}")
            if previous is not None and count == 740:
                assert max(abs(gap - previous)) < 0.035
                assert max(inner_error, outer_error) < 0.12
                assert min(abs(gap)) > 0.16
            previous = gap


if __name__ == "__main__":
    main()
