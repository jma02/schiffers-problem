"""Check the stream-coordinate form on a disk eigenfield with nonuniform phase speed."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.special import jv, jvp


def check_form(turns, ellipticity):
    # Both quadratures have angular order turns. Their unequal amplitudes
    # preserve circular streamlines but change the angular coordinate t.
    inner, outer = 1.0, 3.0
    nodes, weights = leggauss(70)
    radius = (inner + outer + (outer - inner) * nodes[:, None]) / 2
    radial_weights = (outer - inner) * weights[:, None] / 2
    angle = 2 * np.pi * np.arange(512)[None, :] / 512
    angular_weight = 2 * np.pi / 512
    radial_mode = jv(turns, radius)
    assert np.all(radial_mode > 0)

    def stream_derivative(r):
        return turns * ellipticity * jv(turns, r) ** 2 / r

    width = quad(stream_derivative, inner, outer)[0]
    stream = np.array([quad(stream_derivative, inner, r)[0] for r in radius[:, 0]])[:, None]
    ds_dr = stream_derivative(radius)
    cos_phase, sin_phase = np.cos(turns * angle), np.sin(turns * angle)
    denominator = cos_phase**2 + (ellipticity * sin_phase) ** 2
    dt_dangle = ellipticity / denominator
    cos_double = (cos_phase**2 - (ellipticity * sin_phase) ** 2) / denominator
    sin_double = 2 * ellipticity * cos_phase * sin_phase / denominator

    radial_profile = np.sin(np.pi * stream / width)
    angular_profile = 1 + 0.3 * cos_double
    profile = radial_profile * angular_profile
    deriv_stream = np.pi / width * np.cos(np.pi * stream / width) * angular_profile
    deriv_phase = -0.6 * turns * radial_profile * sin_double
    amplitude = radial_mode * np.sqrt(denominator)
    deriv_radius = jvp(turns, radius) * np.sqrt(denominator)
    deriv_angle = radial_mode * turns * (ellipticity**2 - 1) * cos_phase * sin_phase / np.sqrt(denominator)

    trial = amplitude * profile
    trial_radius = deriv_radius * profile + amplitude * deriv_stream * ds_dr
    trial_angle = deriv_angle * profile + amplitude * deriv_phase * dt_dangle
    plane = radius * (trial_radius**2 - trial**2) + trial_angle**2 / radius
    cylinder = ds_dr * dt_dangle * (
        turns * amplitude**4 * deriv_stream**2 + deriv_phase**2 / turns - turns * profile**2
    )
    plane_form = np.sum(radial_weights * plane) * angular_weight
    cylinder_form = np.sum(radial_weights * cylinder) * angular_weight
    assert np.isclose(plane_form, cylinder_form, rtol=1e-11, atol=1e-11)
    print(f"m={turns}, ratio={ellipticity}: physical {plane_form:.10f}, cylinder {cylinder_form:.10f}")


if __name__ == "__main__":
    check_form(1, 0.55)
    check_form(2, 1.6)
