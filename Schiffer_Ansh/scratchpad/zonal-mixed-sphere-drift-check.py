"""Check the second normal determinant coefficient on a sound-hard unit sphere."""

from __future__ import annotations

import math


def spherical_j(order: int, argument: float) -> float:
    """The origin-convergent spherical Bessel series, stable at high order."""
    leading = argument**order / math.prod(range(1, 2 * order + 2, 2))
    power_term = 1.0
    power_sum = 1.0
    for step in range(1, 100):
        power_term *= -argument**2 / (2 * step * (2 * order + 2 * step + 1))
        power_sum += power_term
        if abs(power_term) < 1e-18 * max(abs(power_sum), 1e-20):
            break
    return leading * power_sum


def partial_modes(wavenumber: float, height: float, terms: int):
    """Radial values and height derivatives at radius exp(height)."""
    def functions(argument):
        regular = [spherical_j(order, argument) for order in range(terms + 1)]
        neumann = [-math.cos(argument) / argument,
                   -math.cos(argument) / argument**2 - math.sin(argument) / argument]
        for order in range(1, terms):
            neumann.append((2 * order + 1) * neumann[-1] / argument - neumann[-2])
        outgoing = [complex(j, y) for j, y in zip(regular, neumann)]
        return regular, outgoing

    def derivative(values, order, argument):
        return order * values[order] / argument - values[order + 1]

    surface_j, surface_h = functions(wavenumber)
    argument = wavenumber * math.exp(height)
    radial_j, radial_h = functions(argument)
    for order in range(terms):
        coefficient = derivative(surface_j, order, wavenumber) / derivative(
            surface_h, order, wavenumber
        )
        plane_factor = (2 * order + 1) * 1j**order
        value = plane_factor * (radial_j[order] - coefficient * radial_h[order])
        slope = plane_factor * argument * (
            derivative(radial_j, order, argument)
            - coefficient * derivative(radial_h, order, argument)
        )
        yield order, value, slope


def field(wavenumber: float, angle: float, height: float, terms: int):
    """Return the field, angular derivative, height derivative and wall A."""
    cosine, sine = math.cos(angle), math.sin(angle)
    value = angle_slope = height_slope = curvature = 0j
    previous, current = 0.0, 1.0
    for order, radial, radial_slope in partial_modes(wavenumber, height, terms):
        angle_polynomial_slope = order * (cosine * current - previous) / sine
        value += radial * current
        angle_slope += radial * angle_polynomial_slope
        height_slope += radial_slope * current
        curvature += radial * (order * (order + 1) - wavenumber**2) * current
        previous, current = current, (
            (2 * order + 1) * cosine * current - order * previous
        ) / (order + 1)
    return value, angle_slope, height_slope, curvature


def bracket(first: complex, second: complex) -> float:
    return (first.conjugate() * second).imag


def check(wavenumber: float, angle: float, terms: int) -> tuple[float, float]:
    trace, tangent, surface_slope, normal_second = field(wavenumber, angle, 0, terms)
    assert abs(surface_slope) < 1e-12
    first = bracket(tangent, normal_second)
    predicted = -(2 * wavenumber**2 * bracket(tangent, trace) + first) / 2

    def second_quotient(height):
        _, angular, normal, _ = field(wavenumber, angle, height, terms)
        return (bracket(angular, normal) - height * first) / height**2

    height = 0.0005
    measured = 2 * second_quotient(height / 2) - second_quotient(height)
    scale = max(1.0, abs(predicted))
    return abs(measured - predicted) / scale, predicted


if __name__ == "__main__":
    cases = [(k, angle) for k in (1.5, 3.0, 5.0)
             for angle in (0.29, 0.8, 1.22, 2.1, 2.7)]
    errors = []
    truncation_change = []
    for wavenumber, angle in cases:
        error, prediction = check(wavenumber, angle, 35)
        _, larger_prediction = check(wavenumber, angle, 42)
        errors.append(error)
        truncation_change.append(abs(prediction - larger_prediction))
    print(f"{len(cases)} physical sphere tests; maximum scaled error {max(errors):.3e}")
    print(f"maximum coefficient change from 35 to 42 modes {max(truncation_change):.3e}")
    assert max(errors) < 4.0e-5
    assert max(truncation_change) < 1.0e-11
