"""Numerical controls for the two-sign estimate, in two dimensions with k=1."""

import numpy as np
from scipy.special import hankel1, jn_zeros, jv


def lift_mass(trace, b):
    """Squared L² norm in B_b of the ordinary harmonic lift of a rim trace."""
    size = trace.size
    order = abs(np.fft.fftfreq(size, 1 / size))
    coeff = np.fft.fft(trace) / size
    return 2 * np.pi * b**2 * np.sum(abs(coeff) ** 2 / (2 * order + 2))


def two_sign_ceiling(trace, b, inner_radius):
    ell = (jn_zeros(1, 1)[0] / b) ** 2
    delta = min(b - inner_radius, jn_zeros(0, 1)[0])
    radial_mass = np.pi * delta**2 * (jv(0, delta) ** 2 + jv(1, delta) ** 2)
    mass = lift_mass(trace.clip(min=0), b) + lift_mass((-trace).clip(min=0), b)
    return ell / (ell - 1) * np.sqrt(mass / radial_mass)


def regular_dipole(angles):
    # A local disk boundary value problem with fixed rim pressure exp(i theta).
    peak_radius = 1.8
    for b in [3.6, 3.74, 3.81, 3.829]:
        floor = abs(jv(1, peak_radius) / jv(1, b))
        ceiling = two_sign_ceiling(np.cos(angles), b, peak_radius)
        assert 0 < floor < ceiling
        print(f"Local disk b={b:.3f}: winding floor {floor:.3f}, ceiling {ceiling:.3f}")
    assert abs(jv(1, jn_zeros(1, 1)[0])) < 1e-14


def physical_disk(angles):
    # Exact outgoing partial-wave series for a unit sound-soft disk. Apply the
    # sign estimate to the entire native fluid, using its full rim data.
    b, inner_radius = 3.6, 2.0
    orders = np.arange(35)
    coeff = -(1j**orders) * jv(orders, 1) / hankel1(orders, 1)
    coeff[1:] *= 2
    cosines = np.cos(orders[:, None] * angles)

    def pressure(radius):
        radius = np.asarray(radius).reshape(-1, 1)
        incoming = np.exp(1j * radius * np.cos(angles))
        return incoming + (hankel1(orders, radius) * coeff) @ cosines

    assert np.max(abs(pressure(1))) < 2e-14
    rim = pressure(b)[0]
    inside = pressure(np.linspace(1.0, inner_radius, 76))
    rim_measure = 2 * np.pi * b / len(rim)
    gram_minimum = 0.5 * rim_measure * (np.sum(abs(rim) ** 2) - abs(np.sum(rim**2)))
    phase = 0.5 * (np.angle(np.sum(rim**2)) + np.pi)
    assert np.isclose(gram_minimum, rim_measure * np.sum((rim * np.exp(-1j*phase)).real**2))

    worst_ratio = 0.0
    for phase in np.linspace(0, np.pi, 48, endpoint=False):
        rotation = np.exp(-1j * phase)
        signs = (inside * rotation).real
        opposed_floor = min(np.max(signs), -np.min(signs))
        ceiling = two_sign_ceiling((rim * rotation).real, b, inner_radius)
        worst_ratio = max(worst_ratio, opposed_floor / ceiling)
    assert 0 < worst_ratio < 1
    print(f"Physical disk: largest sampled two-sign floor / ceiling {worst_ratio:.5f}")


if __name__ == "__main__":
    angles = 2 * np.pi * np.arange(2048) / 2048
    regular_dipole(angles)
    physical_disk(angles)
