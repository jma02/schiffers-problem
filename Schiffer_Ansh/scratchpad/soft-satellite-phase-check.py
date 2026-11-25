"""A real-axis check of the free-space ball response in three dimensions."""

import cmath
import math
from fractions import Fraction


def spherical_j(order, argument):
    term = argument**order / math.prod(range(1, 2 * order + 2, 2))
    value = term
    for j in range(1, 65):
        term *= -argument**2 / (2 * j * (2 * order + 2 * j + 1))
        value += term
        if abs(term) < 1e-20 * max(abs(value), 1e-100):
            break
    return value


def hankel_table(argument, limit):
    neumann = [-math.cos(argument) / argument]
    neumann.append(neumann[0] / argument - math.sin(argument) / argument)
    for ell in range(1, limit):
        neumann.append((2 * ell + 1) * neumann[-1] / argument - neumann[-2])
    return [complex(spherical_j(ell, argument), neumann[ell]) for ell in range(limit + 1)]


def ball_response(radius, center, observation, limit=18):
    """Return minus the scattered field divided by the physical ball radius."""
    ka = math.pi * radius
    kdist = math.pi * abs(observation - center)
    boundary = hankel_table(ka, limit)
    outgoing = hankel_table(kdist, limit)
    observation_sign = 1 if observation > center else -1
    expansion = sum(
        (2 * ell + 1) * (1j * observation_sign) ** ell
        * spherical_j(ell, ka) * outgoing[ell] / boundary[ell]
        for ell in range(limit + 1)
    )
    return cmath.exp(1j * math.pi * center) * expansion / radius


def main():
    centers = [Fraction(5, 4), Fraction(9, 4)]
    rows = [(1 / r, -1 / (r - 1)) for r in centers]
    determinant = rows[0][0] * rows[1][1] - rows[0][1] * rows[1][0]
    assert determinant == Fraction(256, 225)
    last_error = None
    for step in range(7):
        radius = 1 / (64 * 2**step)
        errors = []
        for center in centers + [Fraction(3, 2), Fraction(5, 2)]:
            for observation in [0, 1]:
                distance = float(center - observation)
                expected = cmath.exp(1j * math.pi * (float(center) + distance)) / distance
                actual = ball_response(radius, float(center), observation)
                errors.append(abs(actual - expected))
                assert abs(actual - ball_response(radius, float(center), observation, 14)) < 1e-11
                if center not in centers:
                    assert abs(expected.imag) < 1e-13
        error = max(errors)
        if last_error is not None:
            assert error < 0.53 * last_error
        last_error = error
    print(f"Physical probe determinant {determinant}; final maximum complex error {error:.8g}")


if __name__ == "__main__":
    main()
