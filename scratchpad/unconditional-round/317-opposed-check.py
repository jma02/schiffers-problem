"""Quadrature checks for the opposed mass estimate at k=1."""

import math

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.ndimage import label
from scipy.optimize import brentq
from scipy.special import hankel1, jn_zeros, jv, jvp


def disk_mode():
    radius = jn_zeros(1, 1)[0]
    nodes, weights = leggauss(140)
    radial = radius * (1 + nodes[:, None]) / 2
    angle = 2 * np.pi * (np.arange(2048)[None, :] + 0.25) / 2048
    area_weights = radial * (radius * weights[:, None] / 2) * (2 * np.pi / 2048)

    def integrate(value):
        return np.sum(value * area_weights)

    cosine, sine = np.cos(angle), np.sin(angle)
    ellipticity = 0.55
    angular_mode = cosine + 1j * ellipticity * sine
    radial_mode = jv(1, radial)
    field = radial_mode * angular_mode
    grad_r = jvp(1, radial) * angular_mode
    grad_t = radial_mode * (-sine + 1j * ellipticity * cosine) / radial
    mass = integrate(abs(field) ** 2)
    rho = abs(field)
    rho_r = np.real(field.conj() * grad_r) / rho
    rho_t = np.real(field.conj() * grad_t) / rho
    rho_x = cosine * rho_r - sine * rho_t
    current_t = np.imag(field.conj() * grad_t)
    current_x = -sine * current_t
    phase_density = (current_t / rho) ** 2
    phase_energy = integrate(phase_density)

    gauge = np.exp(-1j * (radial * cosine + 0.3))
    gauged = gauge * field
    opposed = gauged.real < 0
    negative = np.maximum(-gauged.real, 0)
    negative_r = -opposed.astype(float) * np.real(gauge * (grad_r - 1j * cosine * field))
    negative_t = -opposed.astype(float) * np.real(gauge * (grad_t + 1j * sine * field))
    work = integrate(
        negative * rho - negative_r * rho_r - negative_t * rho_t - negative / rho * current_x
    )
    # Angular sign indicators are sampled on the grid. This tolerance is for
    # quadrature at their jumps, independent of the analytic inequalities.
    assert abs(work - phase_energy / np.pi) < 0.001 * mass

    tau = 0.7
    phase = np.angle(gauged)
    peak = tau * np.tan(tau * np.pi / 2)
    favorable = abs(phase) <= np.pi / 2
    v = (2 * peak / np.pi) * (phase - np.sign(phase) * np.pi)
    v[favorable] = -tau * np.tan(tau * phase[favorable])
    dv = np.full(phase.shape, 2 * peak / np.pi)
    dv[favorable] = -tau**2 - v[favorable] ** 2
    square = integrate((rho_x + v * rho) ** 2)
    expanded = integrate(rho_x**2 + (dv + v**2) * rho**2 - dv * phase_density)
    assert abs(square - expanded) < 0.001 * mass

    m = integrate(opposed * rho**2) / mass
    t = phase_energy / mass
    assert t / np.pi <= m + np.sqrt((4 - 3 * t) * m)
    print(f"Disk doublet: phase energy fraction {t:.6f}, opposed mass fraction {m:.6f}")
    print(f"Normalized integration residuals {abs(work-phase_energy/np.pi)/mass:.2g}, "
          f"{abs(square-expanded)/mass:.2g}")


def rectangular_limit():
    for dimension in (2, 3, 5):
        ratios = []
        for order in (16, 64, 256):
            b_squared = 3 / (4 * order**2 + 3 * dimension - 7)
            a = math.sqrt(1 - (dimension - 1) * b_squared)
            assert math.isclose(a**2 / 4 + (order**2 + dimension - 2) * b_squared, 1)
            deficit = (dimension - 1) * b_squared / (1 + a)
            # Scale each tiny integration interval to unit length.
            m_zero = 0
            for index in (1, 2):
                end = index * math.pi * deficit
                m_zero += end * quad(lambda u: math.sin(end * u) ** 2, 0, 1)[0] / math.pi
            ratios.append(m_zero / (3 * math.pi**2 * deficit**3))
        assert abs(ratios[-1] - 1) < 1e-8
        print(f"Box in dimension {dimension}: opposed mass / cubic asymptote "
              f"{ratios[0]:.8f}, {ratios[1]:.8f}, {ratios[2]:.8f}")


def physical_disk_peak():
    # The physical disk has no bounded chamber of total pressure. The check
    # concerns an excursion of the scattered pressure, whose wall modulus is one.
    disk_radius = 3.0
    peak_radius = 4.05
    angle_step = 2 * np.pi / 720
    radial_step = 1 / 150
    radius = disk_radius + (np.arange(750) + 0.5) * radial_step
    angle = (np.arange(720) + 0.5) * angle_step - np.pi
    mode = np.arange(30)
    coefficients = -1j**mode * jv(mode, disk_radius) / hankel1(mode, disk_radius)
    coefficients[1:] *= 2
    peak_value = np.dot(hankel1(mode, peak_radius), coefficients)
    phase = np.conj(peak_value) / abs(peak_value)
    fields = (coefficients * hankel1(mode, radius[:, None])) @ np.cos(mode[:, None] * angle)
    pressure = (phase * fields).real
    components, _ = label(pressure > 1)
    point = (np.argmin(abs(radius - peak_radius)), np.argmin(abs(angle)))
    component = components == components[point]
    assert components[point] != 0
    assert not np.any(component[-1]) and not np.any(component[:, [0, -1]])
    threshold = 1.01
    measured_area = np.sum((component & (pressure > threshold)) * radius[:, None]) * radial_step * angle_step
    profile_radius = brentq(lambda x: jv(0, x) - threshold / abs(peak_value), 0, jn_zeros(0, 1)[0])
    lower_area = np.pi * profile_radius**2
    assert measured_area > lower_area > 0
    print(f"Physical disk: peak sample {abs(peak_value):.6f}, single-quadrature area "
          f"{measured_area:.6f}, radial lower bound {lower_area:.6f}")


if __name__ == "__main__":
    disk_mode()
    rectangular_limit()
    physical_disk_peak()
