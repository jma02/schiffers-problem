"""Three-dimensional sphere tests for one plane wave, using the standard library."""

import math


def spherical_j(order, t):
    # Convergent Taylor series, intended here for t <= 6 and moderate orders.
    term = 1.0
    for n in range(1, order + 1):
        term *= t / (2 * n + 1)
    terms = [term]
    for n in range(1, 120):
        term *= -t * t / (2 * n * (2 * order + 2 * n + 1))
        terms.append(term)
        if abs(term) <= 1e-17 * abs(terms[0]):
            break
    return math.fsum(terms)


def spherical_y(order, t):
    earlier = -math.cos(t) / t
    if order == 0:
        return earlier
    current = earlier / t - math.sin(t) / t
    for n in range(1, order):
        earlier, current = current, (2 * n + 1) * current / t - earlier
    return current


def scattering_coefficient(order, t, condition):
    regular = spherical_j(order, t)
    singular = spherical_y(order, t)
    if condition == "hard":
        regular = order * regular / t - spherical_j(order + 1, t)
        singular = order * singular / t - spherical_y(order + 1, t)
    return -regular / complex(regular, singular)


def radius_estimate(order, t, condition):
    low = scattering_coefficient(order, t, condition)
    high = scattering_coefficient(order + 1, t, condition)
    return math.sqrt((2 * order + 1) * (2 * order + 3) * abs(high / low))


if __name__ == "__main__":
    print("     ka    BC       L=8      L=16      L=32")
    for size in [0.75, math.pi, 6.0]:
        for condition in ["soft", "hard"]:
            estimates = [radius_estimate(n, size, condition) for n in [8, 16, 32]]
            print(f"{size:7.4f}  {condition:>4} " + " ".join(f"{v:9.5f}" for v in estimates))
    print("At ka=pi, soft partial-wave magnitudes")
    for n in [0, 1, 8, 16, 32]:
        print(f"ell={n:2d}  {abs(scattering_coefficient(n, math.pi, 'soft')):.4e}")
