"""Mean of the continued hard-ball total field on a nonround gap (NumPy/SciPy)."""

from math import cos, exp, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import eval_legendre, spherical_jn, spherical_yn


def gap_mean(z, polar, azimuthal, radial, cutoff):
    # Dimensionless geometry: outer unit sphere minus a triaxial ellipsoid.
    mu, wm = leggauss(polar)
    mu = mu[:, None]
    phi = (2 * pi / azimuthal) * np.arange(azimuthal)
    wx, wy = np.sqrt(1 - mu**2) * np.cos(phi), np.sqrt(1 - mu**2) * np.sin(phi)
    axes = (0.90, 0.75, 0.60)
    inner = 1 / np.sqrt((wx / axes[0])**2 + (wy / axes[1])**2 + (mu / axes[2])**2)
    t = (2 * wx - wy + 3 * mu)[:, :, None] / sqrt(14)
    xi, wr = leggauss(radial)
    half_gap = (1 - inner[:, :, None]) / 2
    rho = 1 - half_gap * (1 - xi)
    weight = wm[:, None, None] * (2 * pi / azimuthal) * half_gap * wr * rho**2
    field = np.exp(1j * z * rho * t)
    for n in range(cutoff + 1):
        dj, dy = spherical_jn(n, z, True), spherical_yn(n, z, True)
        c = -dj / complex(dj, dy)
        h = spherical_jn(n, z * rho) + 1j * spherical_yn(n, z * rho)
        field += (2 * n + 1) * 1j**n * c * h * eval_legendre(n, t)
    volume = weight.sum()
    exact_volume = (4 * pi / 3) * (1 - np.prod(axes))
    return (weight * field).sum() / volume, abs(volume / exact_volume - 1)


if __name__ == "__main__":
    z, eta = 0.1, 0.5
    gradient_bound = z * exp(z) * (7 * z + 5 * z**2 + 4 * z**3 / 3)
    real_lower = cos(1) - exp(z / eta) * (z / eta + z**2 / 3) / eta
    print(f"ka={z}: gradient bound={gradient_bound:.9f}, real part >= {real_lower:.9f}")
    assert gradient_bound < 1 and real_lower > 0
    estimates = []
    for resolution in ((16, 32, 5, 6), (32, 64, 10, 12)):
        mean, error = gap_mean(z, *resolution)
        print(f"  {resolution}: mean={mean:.10f}, relative volume error={error:.2e}")
        assert error < 1e-8 and mean.real > real_lower
        estimates.append(mean)
    assert abs(estimates[0] - estimates[1]) < 1e-8
