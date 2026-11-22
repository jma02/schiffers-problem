"""Independent floating-point checks for planar-ellipse-two-mathieu-receivers.md.

Dependencies: Python 3 and NumPy. The analytic proof does not depend on these checks.
"""

from math import ceil, cos, pi, sin, sqrt

import numpy as np


def angular_mode(c, degree, odd, angle_grid):
    indices = np.arange(int(odd), 31)
    trig = np.sin if odd else np.cos
    scales = np.where(indices == 0, sqrt(2 * pi), sqrt(pi))

    def basis(angles):
        return trig(np.outer(angles, indices)) / scales

    quadrature = 2 * pi / len(angle_grid)
    values = basis(angle_grid)
    operator = np.diag(indices**2) + quadrature * (
        values.T @ ((c * np.cos(angle_grid))[:, None] ** 2 * values)
    )
    eigenvalues, eigenvectors = np.linalg.eigh(operator)
    index = degree - int(odd)
    coeff = eigenvectors[:, index]
    return eigenvalues[index], lambda angles: basis(angles) @ coeff


def far_start(c, eigenvalue, degree, z):
    # Solve 2i A' + A'' - V A=0 in inverse powers for u=e^{iz-i phase} A.
    leading = eigenvalue - c**2 - 0.25
    coeff = [1 + 0j]
    for order in range(2, 14):
        previous = (order - 2) * (order - 1) * coeff[order - 2]
        for j in range(1, order // 2 + 1):
            potential_coeff = (leading - 0.75 * (j - 1)) * c ** (2 * j - 2)
            previous -= potential_coeff * coeff[order - 2 * j]
        coeff.append(previous / (2j * (order - 1)))
    phase = np.exp(1j * (z - degree * pi / 2 - pi / 4))
    amplitude = sum(value / z**j for j, value in enumerate(coeff))
    derivative = -sum(j * value / z ** (j + 1) for j, value in enumerate(coeff))
    return phase * amplitude, phase * (1j * amplitude + derivative)


def fixed_z_mode(c, eigenvalue, degree, target):
    start = max(100.0, target)
    u, derivative = far_start(c, eigenvalue, degree, start)
    leading = eigenvalue - c**2 - 0.25

    def multiplier(z):
        p = z**2 - c**2
        return leading / p - 0.75 * c**2 / p**2 - 1

    steps = max(1, ceil((start - target) / 0.005))
    step = (target - start) / steps
    for index in range(steps):
        z = start + index * step
        mid = multiplier(z + step / 2)
        v1, w1 = derivative, multiplier(z) * u
        v2, w2 = derivative + step * w1 / 2, mid * (u + step * v1 / 2)
        v3, w3 = derivative + step * w2 / 2, mid * (u + step * v2 / 2)
        v4, w4 = derivative + step * w3, multiplier(z + step) * (u + step * v3)
        u += step * (v1 + 2 * v2 + 2 * v3 + v4) / 6
        derivative += step * (w1 + 2 * w2 + 2 * w3 + w4) / 6
    p = target**2 - c**2
    radial = u / p**0.25
    radial_mu = p**0.25 * (derivative - target * u / (2 * p))
    return radial, radial_mu


def run():
    angles = np.arange(2048) * 2 * pi / 2048
    c, degree = 1.3, 4
    flux_error = projection_error = derivative_error = 0.0
    for incidence in [0.0, pi / 9, 0.91]:
        chosen = []
        parities = []
        for j in [degree, degree + 1]:
            options = [angular_mode(c, j, odd, angles) for odd in [False, True]]
            parity = int(abs(options[1][1]([incidence])[0]) > abs(options[0][1]([incidence])[0]))
            eigenvalue, mode = options[parity]
            parities.append("odd" if parity else "even")
            chosen.append((j, eigenvalue, mode))
            for z in [2.5, 7.0, 18.0]:
                radial, radial_mu = fixed_z_mode(c, eigenvalue, j, z)
                flux_error = max(flux_error, abs((radial.conjugate() * radial_mu).imag - 1))
                sin_axis = sqrt(z**2 - c**2)
                wave = np.exp(1j * (z * np.cos(angles) * cos(incidence)
                                      + sin_axis * np.sin(angles) * sin(incidence)))
                wave_mu = 1j * (sin_axis * np.cos(angles) * cos(incidence)
                                 + z * np.sin(angles) * sin(incidence)) * wave
                calibration = sqrt(pi / 2) / (1j**j * mode([incidence])[0])
                native = calibration * np.mean(wave * mode(angles))
                native_mu = calibration * np.mean(wave_mu * mode(angles))
                projection_error = max(projection_error, abs(native - radial.real))
                derivative_error = max(derivative_error, abs(native_mu - radial_mu.real))
        delta = chosen[1][1] - chosen[0][1]
        for z in [1000.0, 8000.0]:
            modes = [fixed_z_mode(c, lam, j, z) for j, lam, _ in chosen]
            readings = []
            for label in [0, 1]:
                total = -sum(pair[label].conjugate() / pair[label] for pair in modes)
                decoder = total / abs(total) * np.exp(2j * delta / abs(total))
                readings.append(float(decoder.real))
                assert (-1) ** (degree + label) * decoder.real > 0.99
            print(f"d={incidence:.5f}, modes={parities}, z={z:.0f}, "
                  f"decoder real (D,H)=({readings[0]:.9f}, {readings[1]:.9f})")
    print(f"max error: flux {flux_error:.3g}, incident value {projection_error:.3g}, "
          f"incident mu derivative {derivative_error:.3g}")
    assert max(flux_error, projection_error, derivative_error) < 1e-7


if __name__ == "__main__":
    run()
