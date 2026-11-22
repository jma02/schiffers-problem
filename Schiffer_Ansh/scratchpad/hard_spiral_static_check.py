"""Check the hidden static Neumann primitive for the two bounded univalent spirals."""

import cmath
import math


SHIFT = 30.0
BETA = 1.0 / 3.0
POWER = 1.0 / 12.0
SCALE = 1.0e-4
PERTURBATION = 1.0e-6
EXPONENT = POWER / BETA


def spiral(u, sign):
    return u ** (-POWER) * cmath.exp(sign * 1j * u**BETA)


def disk_spirals(zeta):
    u = SHIFT - cmath.log(1.0 - zeta)
    values = [spiral(u, sign) for sign in (1, -1)]
    derivatives = [
        value * (-POWER / u + sign * 1j * BETA * u ** (BETA - 1))
        / (1.0 - zeta)
        for value, sign in zip(values, (1, -1))
    ]
    return *values, *derivatives


def lacunary(zeta):
    value = 0j
    derivative = 0j
    for j in range(1, 22):
        n = 2**j
        weight = float(n) ** -3
        value += weight * zeta**n
        derivative += n * weight * zeta ** (n - 1)
    return value, derivative


X0, Y0, GAMMA, GAMMA_CONJ = disk_spirals(0j)
NORMALIZATION = GAMMA_CONJ / GAMMA


def physical_reflected_derivative(parameter):
    # At z=1/conj(parameter) the exterior disk coordinate is very close to 0.
    # Solve its scalar characteristic inverse independently of the spiral tail.
    delta_x = SCALE * parameter.conjugate()
    zeta = delta_x / GAMMA
    for _ in range(3):
        x, _, dx, _ = disk_spirals(zeta)
        zeta -= (x - X0 - delta_x) / dx
    x, y, dx, dy = disk_spirals(zeta)
    _, dp = lacunary(zeta)
    # Both x-X0 and y-Y0 are small on this exterior sheet. Use the known
    # delta_x in the numerator to avoid an additional cancellation.
    ratio = NORMALIZATION * (dy / (y - Y0) ** 2 - PERTURBATION * dp)
    ratio *= delta_x**2 / dx
    return ratio.conjugate()


def integrand(phase):
    x = phase ** (-EXPONENT) * cmath.exp(1j * phase)
    y = x.conjugate()
    parameter = SCALE / (x - X0)
    # The constant part of f integrates exactly to a bounded endpoint term.
    # Subtract it here to improve quadrature on the converging spiral.
    physical_difference = y / (Y0 * (y - Y0))
    u = phase ** (1.0 / BETA)
    if u < SHIFT + 38:
        zeta = 1.0 - math.exp(SHIFT - u)
        physical_difference += PERTURBATION * (lacunary(zeta)[0] - 1.0 / 7.0)
    dx = x * (1j - EXPONENT / phase)
    return NORMALIZATION * physical_difference * dx * physical_reflected_derivative(parameter)


def main():
    endpoint = -SCALE / X0
    leading = -(1j * NORMALIZATION / Y0**2)
    leading *= physical_reflected_derivative(endpoint) / (1.0 - 2.0 * EXPONENT)
    print(f"Predicted positive primitive coefficient {leading.real:.9f}")
    print("phase      normalized real increment")
    old_phase = 8.0
    old_value = integrand(old_phase)
    for phase in (32, 128, 512, 2048, 8192):
        start = old_phase
        count = math.ceil((phase - start) * 5)
        step = (phase - start) / count
        integral = 0j
        for index in range(1, count + 1):
            new_phase = start + index * step
            new_value = integrand(new_phase)
            integral += step * (old_value + new_value) / 2
            old_value = new_value
        denominator = leading.real * (phase ** (1 - 2 * EXPONENT) - start ** (1 - 2 * EXPONENT))
        print(f"{phase:5d}      {integral.real / denominator:.8f}")
        old_phase = float(phase)


if __name__ == "__main__":
    main()
