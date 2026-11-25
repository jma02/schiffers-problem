"""Exact scalar blindness margin and calibrated angular-norm series in 3D."""

from fractions import Fraction as Q
from math import factorial, prod


def odd_factorial(degree):
    return prod(range(1, degree + 1, 2))


def blind_focus_gap():
    radius = Q(1, 8)
    high_orders = radius**3 / ((1 - radius**2) * (1 - radius**2 / 2))
    dipole_reading = (radius - radius**3 / 6) * Q(7, 22) - high_orders
    assert dipole_reading > 18 * high_orders
    return dipole_reading / high_orders


def check_focus_series(order):
    # Taylor coefficients in ascending powers of kr.  Square and sum
    # the discarded finite list of spherical Bessel functions.
    limit = 2 * order
    norm_squared = [Q(1)] + [Q(0)] * limit
    for ell in range(1, order):
        terms = {}
        for power in range(ell, limit + 1, 2):
            j = (power - ell) // 2
            terms[power] = Q((-1)**j, 2**j * factorial(j) * odd_factorial(2 * ell + 2 * j + 1))
        for p, cp in terms.items():
            for q, cq in terms.items():
                if p + q <= limit:
                    norm_squared[p + q] -= (2 * ell + 1) * cp * cq

    norm = [Q(1)] + [Q(0)] * limit
    for degree in range(1, limit + 1):
        cross = sum(norm[j] * norm[degree - j] for j in range(1, degree))
        norm[degree] = (norm_squared[degree] - cross) / 2
    laplacian_plus_one = [
        norm[j] + (j + 2) * (j + 3) * norm[j + 2]
        for j in range(limit - 1)
    ]
    assert not any(laplacian_plus_one[:-1])
    assert laplacian_plus_one[-1] == Q(order, odd_factorial(2 * order - 1)**2)
    return laplacian_plus_one[-1]


if __name__ == "__main__":
    print(f"physical vector-to-scalar certificate exceeds {blind_focus_gap()} > 18")
    for m in range(2, 8):
        print(f"jet order {m}, first phase coefficient {check_focus_series(m)}")
