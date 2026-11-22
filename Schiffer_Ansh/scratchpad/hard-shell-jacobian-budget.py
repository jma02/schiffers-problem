"""Compare the rigorous shell-budget integrand and the one-wave flux on disks.

The quadrature and modal truncations are floating-point experiments, not
interval certificates. The analytic shell bound is proved in the companion.
"""

from cmath import exp
from math import cos, pi, sin, sqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from hard_disk_test import derivative, j, y


def disk_trial(radius, inner_radius, order, radial_nodes):
    modes = []
    for m in range(order + 1):
        dj = derivative(j, m, radius)
        dh = complex(dj, derivative(y, m, radius))
        modes.append((m, 1 if m == 0 else 2, dj / dh))

    far = [
        -mult * sqrt(2 / pi) * exp(-1j * pi / 4) * ratio
        for m, mult, ratio in modes
    ]
    angular_nodes = 4 * order + 16
    transverse_flux = 0.0
    for i in range(angular_nodes):
        angle = 2 * pi * i / angular_nodes
        value = sum(coeff * cos(m * angle) for m, coeff in enumerate(far))
        transverse_flux += abs(value * sin(angle)) ** 2
    transverse_flux *= 2 * pi / angular_nodes

    def energy_density(r):
        total = 0.0
        for m, mult, ratio in modes:
            j0, y0 = j(m, r), y(m, r)
            dj0, dy0 = derivative(j, m, r), derivative(y, m, r)
            value = mult * (1j**m) * (j0 - ratio * complex(j0, y0))
            first = mult * (1j**m) * (dj0 - ratio * complex(dj0, dy0))
            scaled = value / r
            tangent = (first - m * m * scaled) / r
            second = -value - tangent
            mixed = m * (first - scaled) / r
            density = (
                abs(first) ** 2 + abs(m * scaled) ** 2
                + abs(second) ** 2 + 2 * abs(mixed) ** 2 + abs(tangent) ** 2
            )
            total += (2 * pi / mult) * density
        return r * total

    assert radial_nodes % 2 == 0
    step = (radius - inner_radius) / radial_nodes
    integral = energy_density(inner_radius) + energy_density(radius)
    for i in range(1, radial_nodes):
        integral += (4 if i % 2 else 2) * energy_density(inner_radius + i * step)
    return transverse_flux, integral * step / 3


def signed_budget(radius, inner_radius, order, radial_nodes, angular_nodes):
    import numpy as np

    degrees = np.arange(order + 1)
    modes = []
    for m in range(order + 1):
        dj = derivative(j, m, radius)
        ratio = dj / complex(dj, derivative(y, m, radius))
        modes.append(((1 if m == 0 else 2) * (1j**m), ratio))
    angles = 2 * pi * (np.arange(angular_nodes) + 0.5) / angular_nodes
    cosines = np.cos(degrees[:, None] * angles)
    sines = np.sin(degrees[:, None] * angles)
    nodes, weights = np.polynomial.legendre.leggauss(radial_nodes)
    step = (radius - inner_radius) / 2
    integral = 0.0
    for node, weight in zip(nodes, weights):
        r = inner_radius + step * (node + 1)
        coeff = []
        for m, (factor, ratio) in enumerate(modes):
            val, der = j(m, r), derivative(j, m, r)
            coeff.append((factor * (val - ratio * complex(val, y(m, r))),
                          factor * (der - ratio * complex(der, derivative(y, m, r)))))
        value, radial = np.array(coeff).T
        tangential = -degrees * value / r
        h_tt = radial / r - degrees**2 * value / r**2
        h_rr = -value - h_tt
        h_rt = -degrees * (radial / r - value / r**2)
        ur, utt, urr = (np.sum(a[:, None] * cosines, axis=0) for a in (radial, h_tt, h_rr))
        ut, urt = (np.sum(a[:, None] * sines, axis=0) for a in (tangential, h_rt))
        jacobian = -np.imag(np.conjugate(ur) * ut)
        laplacian = -2 * jacobian - 2 * np.imag(np.conjugate(urr) * urt + np.conjugate(urt) * utt)
        density = np.maximum(0, -np.sign(jacobian) * laplacian)
        integral += weight * r * np.mean(density)
    return integral * step * 2 * pi


if __name__ == "__main__":
    for radius, inner in [(1, 0.9), (2, 1.9), (2, 1.8), (4, 3.9), (8, 7.9)]:
        coarse = disk_trial(radius, inner, 20, 40)
        flux, energy = disk_trial(radius, inner, 35, 80)
        assert all(abs(a - b) < 1e-7 * max(1, abs(b)) for a, b in zip(coarse, (flux, energy)))
        print(f"a={radius:g} b={inner:g} 4P={4*flux:.8f} upper={energy:.8f} ratio={energy/(4*flux):.6f}")

    for radius, inner in [(1, 0.9), (2, 1.8), (2, 1.5), (4, 3.5), (8, 7)]:
        flux, energy = disk_trial(radius, inner, 35, 80)
        lo = signed_budget(radius, inner, 25, 48, 512) / (4 * flux)
        hi = signed_budget(radius, inner, 35, 96, 1024) / (4 * flux)
        print(f"a={radius:g} b={inner:g} unsigned ratio={energy/(4*flux):.6f} signed ratios={lo:.6f}, {hi:.6f}")
