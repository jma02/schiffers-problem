"""Check the explicit cutoff by convergent Bessel series and midpoint quadrature."""

import math


def bessel_first_kind(order, x):
    term = (x / 2) ** order / math.factorial(order)
    terms = [term]
    for index in range(1, 60):
        term *= -(x / 2) ** 2 / (index * (index + order))
        terms.append(term)
    return math.fsum(terms)


def first_zero(order, low, high):
    for _ in range(55):
        middle = (low + high) / 2
        if bessel_first_kind(order, middle) > 0:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def radial_mass(rho, j11, count):
    radii = (rho * (i + 0.5) / count for i in range(count))
    return rho / count * math.fsum(r * bessel_first_kind(1, j11 * r) ** 2 for r in radii)


if __name__ == "__main__":
    j11 = first_zero(1, 3.5, 4.0)
    j21 = first_zero(2, 5.0, 5.5)
    a, c = j11**2, j21**2
    coefficient = 2 / (j21 * math.tanh(math.pi * j21))
    print(f"disk threshold {j11:.9f}, next mode {j21:.9f}")
    for count in (500, 2000):
        full = math.pi * radial_mass(1, j11, count)
        for rho in (0.5, 0.8, 0.9, 1.0):
            mass = radial_mass(rho, j11, count) / full
            cutoff = math.sqrt(a + mass * (c - a) / (coefficient * c + mass))
            print(f"samples {count}, reach {rho:.1f}, cutoff {cutoff:.9f}")
