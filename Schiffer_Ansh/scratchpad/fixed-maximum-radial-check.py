"""Exact degree-three determinant and finite-mode spherical Hankel phase tests."""

from cmath import exp, phase
from fractions import Fraction
from math import factorial, pi, sqrt


def hankel_polynomial(degree, x):
    value = 0j
    for j in range(degree + 1):
        coefficient = factorial(degree + j) // (2**j * factorial(j) * factorial(degree - j))
        value = value * x + (1j**j) * coefficient
    return value


def spherical_hankel(degree, x):
    return (-1j) ** (degree + 1) * exp(1j * x) * hankel_polynomial(degree, x) / x ** (degree + 1)


def exact_degree_three(a, step):
    b = a + step
    p = a * b
    real_a, imag_a = a**3 - 15 * a, 6 * a**2 - 15
    real_b, imag_b = b**3 - 15 * b, 6 * b**2 - 15
    determinant = imag_b * real_a - real_b * imag_a
    assert determinant == -3 * step * (2 * p**2 + 15 * p + 75 - 5 * step**2)


def phase_difference(lower_degree, degree_gap, x):
    total = 0.0
    for degree in range(lower_degree, lower_degree + degree_gap):
        quotient = -1j * hankel_polynomial(degree + 1, x) / hankel_polynomial(degree, x)
        total += phase(quotient)
    return total


def find_degree_zero_partner(gap, radial_index, lost_count):
    step = radial_index * pi

    def mismatch(a):
        return (phase_difference(0, gap, a + step)
                - phase_difference(0, gap, a) + lost_count * pi)

    lo, hi = 0.03, 1.0
    assert mismatch(lo) < 0
    while mismatch(hi) <= 0:
        hi *= 2
    for _ in range(70):
        mid = (lo + hi) / 2
        if mismatch(mid) < 0:
            lo = mid
        else:
            hi = mid
    a = (lo + hi) / 2
    for degree in (0, gap):
        ratio = spherical_hankel(degree, a + step) / spherical_hankel(degree, a)
        assert abs(ratio.imag) <= 2e-12 * abs(ratio)
    return a


if __name__ == "__main__":
    exact_count = 0
    for m in range(1, 22):
        for n in range(-12, 13):
            exact_degree_three(Fraction(m, 7), Fraction(n, 5))
            exact_count += 1

    step = 2 * pi
    product = (sqrt(40 * step**2 - 375) - 15) / 4
    expected = (sqrt(step**2 + 4 * product) - step) / 2
    assert abs(find_degree_zero_partner(3, 2, 1) - expected) < 2e-14

    count = 0
    for gap in range(3, 13):
        for radial_index in (3 * gap, 5 * gap):
            for lost_count in range(1, (gap + 1) // 2):
                find_degree_zero_partner(gap, radial_index, lost_count)
                count += 1
    print(f"{exact_count} rational determinant checks and {count + 1} double-wall phase tests passed.")
    print(f"At gap 2*pi the two degree-0/3 radii are {expected:.12f} and {expected + step:.12f}.")
