"""Numerical check of the single-wave outer flux certificate on a soft sphere."""

import math
import numpy as np
from numpy.polynomial.legendre import legder, leggauss, legval


def radial_modes(radius, order):
    """Return j_l and h_l at positive radius, including one derivative order."""
    regular = []
    singular = [-math.cos(radius) / radius,
                -math.cos(radius) / radius**2 - math.sin(radius) / radius]
    prefactor = 1.0
    for ell in range(order + 2):
        if ell:
            prefactor *= radius / (2 * ell + 1)
        series = term = 1.0
        for step in range(1, 100):
            term *= -radius**2 / (2 * step * (2 * ell + 2 * step + 1))
            series += term
            if abs(term) < 1e-19:
                break
        regular.append(prefactor * series)
        if ell >= 2:
            singular.append((2 * ell - 1) * singular[-1] / radius - singular[-2])
    return np.array(regular), np.array(regular) + 1j * np.array(singular)


def evaluate(a, outer, order=42, angles=96, radii=60):
    t, weights = leggauss(angles)
    radial_nodes, radial_weights = leggauss(radii)
    ell = np.arange(order + 1)
    j, h = radial_modes(a, order)
    coefficients = -(2 * ell + 1) * (1j)**ell * j[:-1] / h[:-1]

    def field(r):
        _, modes = radial_modes(r, order)
        amplitudes = coefficients * modes[:-1]
        derivatives = coefficients * (ell * modes[:-1] / r - modes[1:])
        incident = np.exp(1j * r * t)
        u = incident + legval(t, amplitudes)
        ur = 1j * t * incident + legval(t, derivatives)
        ut = 1j * r * incident + legval(t, legder(amplitudes))
        return u, ur, ut, np.sum(np.abs(amplitudes))

    u, ur, ut, epsilon = field(outer)
    norm_grad = abs(ur)**2 + (1 - t**2) * abs(ut / outer)**2
    q = outer * (2 * abs(ur)**2 + abs(u)**2 - norm_grad)
    q += 2 * np.real(np.conj(u) * ur)
    q -= 2 * outer * t * np.imag(np.conj(u) * ur)
    axial_derivative = t * ur + (1 - t**2) * ut / outer
    translation = -2 * np.real(np.conj(axial_derivative) * ur) + t * (norm_grad - abs(u)**2)
    surface = 2 * math.pi * outer**2 * weights
    q0 = surface @ q
    qmax = q0 + outer * abs(surface @ translation)
    cutoff = 2 * (1 - epsilon)**2 * (math.pi / outer)**2 * (4 * math.pi / 3) * math.pi**3
    energy = 0.0
    for x, weight in zip(radial_nodes, radial_weights):
        r = (outer + a + (outer - a) * x) / 2
        u, ur, ut, _ = field(r)
        density = abs(ur - 1j * t * u)**2 + (1 - t**2) * abs(ut / r - 1j * u)**2
        energy += weight * math.pi * (outer - a) * r**2 * (weights @ density)
    _, wall_normal, _, _ = field(a)
    pressure = 2 * math.pi * a**3 * (weights @ abs(wall_normal)**2)
    return epsilon, qmax, cutoff, abs(q0 - pressure - energy) / max(abs(q0), 1e-15)


if __name__ == "__main__":
    for a, outer in [(0.3, 2), (0.8, 3), (1.25, 4), (2, 5)]:
        eps, qmax, threshold, error = evaluate(a, outer)
        print(f"ka={a:.2f}, kT={outer}, exterior amplitude sum={eps:.6f}, "
              f"Q*={qmax:.6f}, threshold={threshold:.6f}, "
              f"passes={eps < 1 and qmax < threshold}, relative identity error={error:.2e}")
