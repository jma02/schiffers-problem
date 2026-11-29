"""Generate a refined chiral Fourier–Bessel witness and three real wall offsets.

The independent acceptance check in counterexample_peripheral_band_doublet_certificate
uses rational arithmetic. This generator only proposes coefficients.
"""

import json
from decimal import Decimal

import mpmath as mp
import numpy as np

from counterexample_peripheral_dipole_tune import PeripheralDoublet


def normalized_bessel_coefficients(order, center):
    """Taylor coefficients of J_n(center*(1+x)) / ((center/2)^n/n!)."""
    scale = (center / 2) ** order / mp.factorial(order)
    value = mp.besselj(order, center)
    derivative = (mp.besselj(order - 1, center) - mp.besselj(order + 1, center)) / 2
    coefficients = [value / scale, center * derivative / scale]
    for power in range(15):
        # Expand the Bessel equation in x. Work at high precision near J_1(center)=0.
        numerator = (power + 1) * (2 * power + 1) * coefficients[power + 1]
        numerator += (power**2 + center**2 - order**2) * coefficients[power]
        if power >= 1:
            numerator += 2 * center**2 * coefficients[power - 1]
        if power >= 2:
            numerator += center**2 * coefficients[power - 2]
        coefficients.append(-numerator / ((power + 1) * (power + 2)))
    return [np.longdouble(str(value)) for value in coefficients]


def precise_trial(path):
    wall = json.loads(path.read_text(), parse_float=Decimal)[0]["wall"]
    wall = np.array([str(x) for x in wall], dtype=np.longdouble)
    model = PeripheralDoublet(np.asarray(wall, float), 44)
    modes = model.m
    _, _, approximate = model.fold(np.zeros(3))
    chiral = approximate[:, 1].astype(np.clongdouble)
    with mp.workdps(75):
        center = mp.mpf("3.8317059702075123156")
        root_shift = np.longdouble(str(mp.besseljzero(1, 1) - center))
        coefficients = np.array(
            [normalized_bessel_coefficients(n, center) for n in range(45)]
        )
        center = np.longdouble(str(center))
    coefficients = coefficients[np.abs(modes)].T

    theta = (2 * np.arccos(np.longdouble(-1)) / 512) * np.arange(
        512, dtype=np.longdouble
    )
    phase = np.exp(np.clongdouble(1j) * theta[:, None] * modes)
    projection = phase.conj().T / len(theta)
    degree = (len(wall) - 1) // 2
    harmonics = np.outer(theta, np.arange(1, degree + 1))
    height = (
        wall[0]
        + np.cos(harmonics) @ wall[1 : degree + 1]
        + np.sin(harmonics) @ wall[degree + 1 :]
    )
    controls = np.column_stack(
        (np.ones_like(theta), np.cos(2 * theta), np.sin(2 * theta))
    )
    offsets = np.zeros(3, dtype=np.longdouble)
    other, dipole = model.other, model.dip
    for _ in range(4):
        x = (height + root_shift + controls @ offsets) / center
        radial = np.zeros(phase.shape, dtype=np.longdouble)
        derivative = radial.copy()
        for coefficient in coefficients[::-1]:
            derivative = derivative * x[:, None] + radial
            radial = radial * x[:, None] + coefficient
        basis = phase * radial
        residual = projection @ (basis @ chiral)
        shape_derivative = ((phase * derivative) @ chiral) / center
        wall_columns = projection @ (shape_derivative[:, None] * controls)
        matrix = np.asarray(projection @ basis, complex)
        rhs = np.column_stack((residual, wall_columns)).astype(complex)

        # Eliminate all angular outputs except ±1. The remaining three real
        # rows determine the three wall controls. The verifier checks every mode.
        eliminated = np.linalg.solve(matrix[np.ix_(other, other)], -rhs[other])
        remaining = rhs[dipole] + matrix[np.ix_(dipole, other)] @ eliminated
        real_rows = np.array([remaining[1].real, remaining[0].real, remaining[0].imag])
        step = np.linalg.solve(real_rows[:, 1:], -real_rows[:, 0])
        offsets += step
        chiral[other] += eliminated[:, 0] + eliminated[:, 1:] @ step

    def decimal(value):
        return np.format_float_scientific(value, precision=24, unique=False)

    return [decimal(value) for value in offsets], [
        [int(mode), decimal(value.real), decimal(value.imag)]
        for mode, value in zip(modes, chiral)
        if value != 0
    ]
