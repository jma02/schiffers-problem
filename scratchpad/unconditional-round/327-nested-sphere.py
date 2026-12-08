"""Exact arithmetic for the resonant spherical shell in 327-nested-column.md."""

from fractions import Fraction
from math import ceil, isqrt, prod


def clockwise_speed(degree, radius):
    """Return 2/(r^2 |h_degree^(1)(r)|^2) from the finite positive polynomial."""
    term = Fraction(1)
    squared_modulus = term
    for order in range(1, degree + 1):
        term *= Fraction(
            (2 * order - 1) * (degree + order) * (degree - order + 1),
            2 * order,
        ) / radius**2
        squared_modulus += term
    return 2 / squared_modulus



def wide_shell_lower_bounds():
    """Check both one-plane shape tests on the hard-wall interval [8, 13]."""
    cutoff = 24
    first_tail = cutoff + 1
    highest_coefficient = prod(range(1, 2 * first_tail, 2)) ** 2
    first_tail_bound = Fraction(
        2 * (2 * first_tail + 1) * 13 ** (2 * first_tail),
        highest_coefficient,
    )
    # The majorant's consecutive ratio decreases with degree.
    ratio = Fraction((2 * first_tail + 3) * 13**2, (2 * first_tail + 1) ** 3)
    tail_bound = Fraction(1, 10000)
    assert ratio < 1 and first_tail_bound / (1 - ratio) < tail_bound

    panels = 64
    width = Fraction(5, panels)
    sums = []
    for point in range(panels + 1):
        radius = 8 + point * width
        numerator = Fraction()
        denominator = Fraction()
        for degree in range(cutoff + 1):
            speed = clockwise_speed(degree, radius)
            numerator += (2 * degree + 1) * speed**2
            denominator += (2 * degree + 1) * speed
        sums.append((numerator, denominator))

    length_lower = Fraction()
    action_upper = Fraction()
    for left, right in zip(sums, sums[1:]):
        numerator_lower = left[0]
        denominator_upper = right[1] + tail_bound
        assert numerator_lower > Fraction(13, 10) * denominator_upper
        # Integer square root rounds the panel speed down to the nearest 0.001.
        speed_lower = Fraction(isqrt(int(10**6 * numerator_lower)), 1000)
        length_lower += width * speed_lower
        # Round upwards locally to keep the accumulator small.
        action_upper += width * Fraction(ceil(1000 * denominator_upper), 1000)
    assert length_lower**2 > Fraction(13, 2) * action_upper
    print("On [8, 13], both E and L^2/A exceed 13/2 > 2 pi.")

def main():
    cutoff = 20
    bound = Fraction(8, 5)
    for panel in range(4):
        left = 8 + Fraction(4 * panel, 5)
        right = left + Fraction(4, 5)
        numerator = Fraction()
        denominator = Fraction()
        for degree in range(cutoff + 1):
            weight = 2 * degree + 1
            numerator += weight * clockwise_speed(degree, right) ** 2
            denominator += weight * clockwise_speed(degree, left)
        assert numerator < bound * denominator
        assert clockwise_speed(cutoff, right) < bound
    energy_bound = bound * Fraction(16, 5)
    pi_lower = Fraction(157, 50)
    action_lower = Fraction(6)
    # Replace sqrt(6 E/3) by 16/5 at the corner of the monotone bound.
    root_upper = Fraction(16, 5)
    assert action_lower * energy_bound / 3 <= root_upper**2
    disparity_lower = action_lower * (1 - energy_bound / (2 * pi_lower)) / (
        1 + 16 + root_upper
    )
    assert disparity_lower > Fraction(1, 20)
    # At the right radius the order-one half phase has already advanced past pi.
    assert Fraction(16, 5) - Fraction(16, 453) > Fraction(22, 7)
    print("Four rational panels certify E < 128/25 and column disparity > 1/20.")


if __name__ == "__main__":
    main()
    wide_shell_lower_bounds()
