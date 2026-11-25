"""Exact margins for the separated-rooms example; no third-party dependencies."""

from fractions import Fraction
from math import factorial

from source_enclosure_check import hankel_modulus_square_factor


def squared_room_norm_upper(x, cutoff=12):
    partial = sum(
        Fraction(2 * degree + 1) / hankel_modulus_square_factor(degree, x)
        for degree in range(cutoff)
    )
    coefficient = 1
    for odd in range(1, 2 * cutoff, 2):
        coefficient *= odd
    next_bound = (2 * cutoff + 1) * x ** (2 * cutoff) / coefficient**2
    ratio = Fraction(2 * cutoff + 3, (2 * cutoff + 1) ** 3) * x**2
    assert ratio < 1
    return partial + next_bound / (1 - ratio)


def squared_layer_bound_upper(inverse_radius, terms=12):
    # A(t)^2 = atanh(1/t)/t.
    s = inverse_radius
    partial = sum(s ** (2 * j + 2) / (2 * j + 1) for j in range(terms))
    first_omitted = s ** (2 * terms + 2) / (2 * terms + 1)
    return partial + first_omitted / (1 - s * s)


def check_first_excited_radius(x):
    # sin(x) - x cos(x) decreases from pi to 3*pi/2, and x is in that range.
    sin_lower = sum((-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1)
                    for j in range(18))
    cos_upper = sum((-1) ** j * x ** (2 * j) / factorial(2 * j)
                    for j in range(17))
    assert Fraction(22, 7) < x < Fraction(3, 2) * Fraction(314, 100)
    assert sin_lower - x * cos_upper > 0


if __name__ == "__main__":
    a = Fraction(9, 5)
    room = Fraction(112, 25)
    b2 = squared_room_norm_upper(a)
    self2 = Fraction(239, 100) ** 2 * squared_layer_bound_upper(a / room)
    assert b2 < Fraction(238, 100) ** 2
    assert self2 < Fraction(989, 1000) ** 2
    check_first_excited_radius(room)
    assert squared_room_norm_upper(Fraction(1, 32)) < 4
    assert Fraction(21, 10) ** 2 * squared_layer_bound_upper(Fraction(1, 32)) < Fraction(7, 100) ** 2
    print("ka=1.8 source norm squared upper", float(b2))
    print("2.39 times the spatial layer factor upper", float(self2) ** 0.5)
