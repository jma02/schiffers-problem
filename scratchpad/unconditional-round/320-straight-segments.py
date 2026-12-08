"""Check the constants and the square showing sharpness in 320-straight-segments.md."""

from fractions import Fraction as F
from math import cos, exp, pi, sin, sqrt


def check_box():
    # k = 1, box 12 by 4, and tau * sqrt(volume) = 1/100.
    pi_lower, pi_upper = F(314, 100), F(22, 7)
    e_upper = F(272, 100)
    length, cutoff = F(4), F(9, 2)
    mass_lower = (1 - F(1, 100)) ** 2 * (1 + cutoff**2 / 16)
    mass_lower -= cutoff**2 / pi_lower**2
    starts_lower = (1 - length / cutoff) * mass_lower * 4 * pi_lower / e_upper
    assert starts_lower > F(8, 100)

    angle_upper = F(253, 1000)
    assert angle_upper - angle_upper**3 / 6 > F(1, 4)
    excursion_lower = length - pi_upper - 2 * angle_upper
    assert excursion_lower > F(35, 100)
    print(f"Certified area per sign > {float(starts_lower):.6f} "
          f"and excursion length > {float(excursion_lower):.6f}.")


def check_square():
    side = pi * sqrt(5)
    threshold = pi / sqrt(1 - (pi / side) ** 2)
    assert abs(threshold - side / 2) < 2e-14

    # A real clock gives cos(alpha)*cos(Y) + sin(alpha)*cos(X) up to
    # a positive factor. This is monotone in X, so checking the two
    # endpoints tests the whole open sign interval at a given height.
    length = 3.3
    cutoff = (length + threshold) / 2
    start_bound = (1 - length / cutoff) * (1 - (cutoff / threshold) ** 2)
    start_bound *= 4 * pi / exp(1)
    assert 0 < start_bound < side * (side / 2 - length)

    cells = 160
    dx, dy = (side - length) / cells, side / cells
    endpoint_cosines = [
        (cos(pi * ((i + 0.5) * dx) / side),
         cos(pi * ((i + 0.5) * dx + length) / side))
        for i in range(cells)
    ]
    y_cosines = [cos(pi * ((j + 0.5) * dy) / side) for j in range(cells)]
    min_sampled_area = side**2
    for clock_index in range(32):
        angle = clock_index * pi / 16
        positive = negative = 0
        for y_cosine in y_cosines:
            offset = cos(angle) * y_cosine
            for left, right in endpoint_cosines:
                v1 = offset + sin(angle) * left
                v2 = offset + sin(angle) * right
                positive += min(v1, v2) > 0
                negative += max(v1, v2) < 0
        min_sampled_area = min(min_sampled_area, dx * dy * min(positive, negative))
    assert min_sampled_area > start_bound
    print(f"Square sharp length {threshold:.8f}; at length {length}, "
          f"exact imaginary-clock area per sign {side * (side / 2 - length):.6f}, "
          f"minimum on sampled clocks {min_sampled_area:.6f}, "
          f"proved lower bound {start_bound:.6f}.")


if __name__ == "__main__":
    check_box()
    check_square()
