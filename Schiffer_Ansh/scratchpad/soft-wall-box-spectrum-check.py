"""Exact planar box-wall spectral certificates for normalized k^2 <= T."""

from functools import cmp_to_key
from math import isqrt


def sign_quadratic(integer, radical):
    """Sign of integer + radical * sqrt(2), using integer arithmetic."""
    if integer == 0 or radical == 0 or (integer > 0) == (radical > 0):
        value = integer + radical
        return (value > 0) - (value < 0)
    square_difference = integer * integer - 2 * radical * radical
    sign = (square_difference > 0) - (square_difference < 0)
    return sign if integer > 0 else -sign


def compare(left, right):
    return sign_quadratic(left[0] - right[0], left[1] - right[1])


def rectangular_levels(upper_energy):
    cutoff = isqrt(9 * upper_energy // 4)
    levels = [
        (m * m, n * n)
        for m in range(1, cutoff + 1)
        for n in range(1, cutoff + 1)
        if sign_quadratic(4 * m * m - 9 * upper_energy, 4 * n * n) <= 0
    ]
    return sorted(levels, key=cmp_to_key(compare))


def certified(numerator, denominator, upper_energy, levels):
    p, q = numerator, denominator
    if q * q * (q - p) <= 2 * upper_energy * p * p * (q + p):
        return False
    left_scale = (q - p) ** 2
    right_scale = (q + p) ** 2
    for low, high in zip(levels, levels[1:]):
        if sign_quadratic(q * q * high[0] - upper_energy * right_scale, q * q * high[1]) >= 0:
            break
        if sign_quadratic(left_scale * high[0] - right_scale * low[0],
                          left_scale * high[1] - right_scale * low[1]) < 0:
            return False
    return True


def largest_grid_width(upper_energy, denominator):
    levels = rectangular_levels(upper_energy)
    first, last = 0, denominator // 2
    while first < last:
        middle = (first + last + 1) // 2
        if certified(middle, denominator, upper_energy, levels):
            first = middle
        else:
            last = middle - 1
    assert certified(first, denominator, upper_energy, levels)
    assert first == denominator // 2 or not certified(first + 1, denominator, upper_energy, levels)
    return len(levels), first


if __name__ == "__main__":
    denominator = 10**10
    for upper_energy in (25, 100, 400, 1600):
        count, p = largest_grid_width(upper_energy, denominator)
        print(f"T={upper_energy:4d}   levels={count:4d}   s={p}/{denominator}")
