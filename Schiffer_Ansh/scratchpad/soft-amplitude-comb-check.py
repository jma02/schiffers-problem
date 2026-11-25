"""Rational receiver gap for the 3D sound-soft ball at k*a = 1/2."""

from fractions import Fraction as Q
from math import cos, pi, sin, tan


def ball_gap():
    radius = Q(1, 2)
    dipole_low = radius / 3 - radius**3 / 30
    dipole_high = radius / 3
    neumann_low = (1 - radius**2 / 2) / radius**2
    neumann_high = (1 + radius**2) / radius**2
    monopole_real = (radius - radius**3 / 6) * (1 - radius**2 / 2)
    dipole_real = 3 * dipole_low * neumann_low / (dipole_high**2 + neumann_high**2)
    absolute_column = radius / ((1 - radius**2) * (1 - radius**2 / 2))
    assert monopole_real > Q(2, 5)
    assert dipole_low == Q(13, 80)
    assert absolute_column == Q(16, 21)
    gap = 4 * Q(2, 5) * dipole_real / (2 * absolute_column)
    assert gap > Q(1, 16)
    return gap


def small_ball_receiver_gain():
    radius = Q(1, 4)
    cosine_lower = 1 - radius**2 / 2
    monopole_lower = radius - radius**3 / 6
    forward_upper = radius / (cosine_lower * (1 - radius**2))
    dipoles_and_higher = radius**2 * forward_upper
    all_receivers_lower = monopole_lower - dipoles_and_higher
    assert all_receivers_lower == Q(4567, 19840)
    assert forward_upper == Q(128, 465)
    assert 3 * all_receivers_lower**2 > (Q(7, 5) * forward_upper)**2
    assert 5 * monopole_lower > 2 * (2 * forward_upper)


def radial_tangencies():
    left, right = 1.2, 1.3
    for _ in range(60):
        middle = (left + right) / 2
        if tan(middle) < middle + pi / 2:
            left = middle
        else:
            right = middle
    angle = (left + right) / 2
    constant = cos(angle)
    tau = pi * sin(angle) * constant / 2
    gamma = pi * constant**2 / 2
    for point in (angle, angle + pi):
        numerator = abs(sin(point)) - tau * sin(point) - gamma * cos(point)
        assert abs(numerator - constant * point) < 1e-14
    for j in range(1, 20001):
        position = j / 1000
        numerator = abs(sin(position)) - tau * sin(position) - gamma * cos(position)
        assert numerator <= constant * position + 1e-14
    return 2 / constant


if __name__ == "__main__":
    print(f"k times the forward/backward amplitude gap exceeds {ball_gap()} > 1/16")
    small_ball_receiver_gain()
    print("ka=1/4 ball has receiver gains >7/5 and >2 by the rational bounds")
    print(f"sharp scalar radial coefficient {radial_tangencies():.10f}")
