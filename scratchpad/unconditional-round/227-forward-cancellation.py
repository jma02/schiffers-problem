"""Sample the exact outgoing field in the forward-cancellation model."""
import numpy as np
from scipy.special import hankel1e, ndtr


def sample_field(order, variance):
    n = np.arange(-order, order + 1)
    v = n / order
    aperture = ndtr((v + 0.5) / np.sqrt(variance)) - ndtr(
        (v - 0.5) / np.sqrt(variance)
    )
    parity = np.where(n % 2, -1, 1)
    column = (-aperture + 1j * parity * np.sqrt(aperture * (2 - aperture))) / 2
    optical_error = np.max(np.abs(np.abs(column) ** 2 + column.real))

    absolute_order = np.abs(n)
    incident_phases = np.array([1, 1j, -1, -1j])[absolute_order % 4]
    transverse = np.linspace(-0.25, 0.25, 33)
    peak = 0.0
    for time in np.linspace(variance, 2 * variance, 9):
        radius = order**2 * time
        angle = transverse / (time * order)
        # Evaluate 1-cos(theta) without subtracting nearly equal numbers.
        relative_phase = 2 * radius * np.sin(angle / 2) ** 2
        hankel = hankel1e(np.arange(order + 1), radius)[absolute_order]
        weights = incident_phases * column * hankel
        total = 1 + np.exp(1j * relative_phase) * (np.exp(1j * np.outer(angle, n)) @ weights)
        peak = max(peak, np.max(np.abs(total)))
    return peak, optical_error


if __name__ == "__main__":
    for m in (512, 2048, 8192):
        tau = 0.025 / np.log(m)
        peak, error = sample_field(m, tau)
        print(f"m={m:4d}  tau={tau:.6g}  sampled peak={peak:.6g}  "
              f"m^(-1/4)={m ** (-0.25):.6g}  optical residual={error:.3g}")
        assert error < 1e-14 and peak < m ** (-0.25)
