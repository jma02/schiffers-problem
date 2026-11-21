"""Check fixed-frequency capacity extraction from separated physical ellipse waves."""

from math import cos, cosh, exp, lgamma, log, pi, sinh, sqrt

import numpy as np


def even_angular_mode(n, q, incident_angle):
    # Orthonormal cosines for the even 2 pi periodic angular Sturm problem.
    indices = np.arange(n + 17, dtype=float)
    angular = np.diag(indices**2)
    angular[1, 1] += q
    for j in range(len(indices) - 2):
        angular[j, j + 2] = angular[j + 2, j] = sqrt(2) * q if j == 0 else q
    eigenvalues, eigenvectors = np.linalg.eigh(angular)
    angular_values = np.cos(indices * incident_angle) / sqrt(pi)
    angular_values[0] /= sqrt(2)
    return eigenvalues[n], float(angular_values @ eigenvectors[:, n])


def propagate(t, target, value, derivative, eigenvalue, q, step_scale):
    """Integrate y''=(lambda-2q cosh(2t))y with a resolved local wave scale."""
    direction = 1 if target > t else -1
    while direction * (target - t) > 1e-14:
        scale = max(1, sqrt(eigenvalue), sqrt(2 * q * cosh(2 * t)))
        step = direction * min(abs(target - t), step_scale / scale)
        start = eigenvalue - 2 * q * cosh(2 * t)
        middle = eigenvalue - 2 * q * cosh(2 * t + step)
        end = eigenvalue - 2 * q * cosh(2 * (t + step))
        k1y, k1v = derivative, start * value
        k2y, k2v = derivative + step * k1v / 2, middle * (value + step * k1y / 2)
        k3y, k3v = derivative + step * k2v / 2, middle * (value + step * k2y / 2)
        k4y, k4v = derivative + step * k3v, end * (value + step * k3y)
        value += step * (k1y + 2 * k2y + 2 * k3y + k4y) / 6
        derivative += step * (k1v + 2 * k2v + 2 * k3v + k4v) / 6
        t += step
    return value, derivative


def log_far_channels(n, q, k, focus, levels, angle, far_multiplier, step_scale):
    eigenvalue, incidence = even_angular_mode(n, q, angle)
    t, y, dy = 0.0, 1.0, 0.0
    regular = []
    for level in levels:
        y, dy = propagate(t, level, y, dy, eigenvalue, q, step_scale)
        regular.append((y, dy))
        t = level

    # Unit-modulus phase is sufficient; normalized WKB data tend to the unit
    # outgoing far coefficient. Check cutoff and step sensitivity in main().
    far_radius = far_multiplier * n / k
    t = log(2 * far_radius / focus)
    potential = 2 * q * cosh(2 * t) - eigenvalue
    frequency = sqrt(potential)
    y = complex(sqrt(k / frequency))
    dy = (1j * frequency - q * sinh(2 * t) / potential) * y
    outgoing = []
    for level in reversed(levels):
        y, dy = propagate(t, level, y, dy, eigenvalue, q, step_scale)
        outgoing.append((y, dy))
        t = level
    outgoing.reverse()

    result = []
    for (v, dv), (h, dh) in zip(regular, outgoing):
        wronskian = v * dh - dv * h
        result.append(log(2 * sqrt(2 * pi * k) * abs(incidence))
                      + log(abs(v)) - log(abs(wronskian)) - log(abs(h)))
    return result


def main():
    k, focus, angle = 1.3, 1.0, 0.27
    q = (k * focus) ** 2 / 4
    s, rho = 0.4, 0.95
    true_capacity = focus * exp(rho) / 2
    print(f"Analytic logarithmic capacity {true_capacity:.9f}")
    print(f"Analytic area coefficient {-q * (sinh(2 * rho) - sinh(2 * s)):.9f}")
    print("order   calibrated estimate     absolute root        corrected absolute      area coefficient")
    for n in (8, 16, 32, 48, 64):
        first, second = log_far_channels(n, q, k, focus, [s, rho], angle, 18, .055)
        refined = log_far_channels(n, q, k, focus, [s, rho], angle, 30, .035)
        assert max(abs(a - b) for a, b in zip((first, second), refined)) < .001
        calibrated = focus * exp(s) / 2 * exp((second - first) / (2 * n))
        absolute = 2 / k * exp((2 * lgamma(n + 1) + second) / (2 * n))
        _, incidence = even_angular_mode(n, q, angle)
        known_factor = (2 * pi) ** 1.5 * n * abs(incidence) / sqrt(k)
        corrected = absolute * exp(-log(known_factor) / (2 * n))
        area_coefficient = n * (second - first - 2 * n * (rho - s))
        print(f"{n:<8}{calibrated:<24.9f}{absolute:<21.9f}{corrected:<24.9f}{area_coefficient:.9f}")


if __name__ == "__main__":
    main()
