"""Exact unit-frequency spherical-wave check for both forward signs."""

import math


def spherical_j(order, radius):
    leading = radius**order / math.prod(range(1, 2 * order + 2, 2))
    total = term = 1.0
    for index in range(1, 50):
        term *= -(radius**2) / (2 * index * (2 * order + 2 * index + 1))
        total += term
        if abs(term) < 1e-19:
            break
    return leading * total


def partial_waves(radius, hard, count=12):
    y = [-math.cos(radius) / radius,
         -math.cos(radius) / radius**2 - math.sin(radius) / radius]
    for order in range(1, count):
        y.append((2 * order + 1) * y[-1] / radius - y[-2])
    coeffs = []
    for order in range(count):
        j = spherical_j(order, radius)
        imag = y[order]
        if hard:
            j = order * j / radius - spherical_j(order + 1, radius)
            imag = order * imag / radius - y[order + 1]
        coeffs.append(-4j * math.pi * (2 * order + 1) * j / complex(j, imag))
    return coeffs


def angular_value(coeffs, cosine):
    p_last, p = 1.0, cosine
    value = coeffs[0] + coeffs[1] * p
    for order in range(1, len(coeffs) - 1):
        p_next = ((2 * order + 1) * cosine * p - order * p_last) / (order + 1)
        value += coeffs[order + 1] * p_next
        p_last, p = p, p_next
    return value


if __name__ == "__main__":
    for radius in [0.1, 0.05, 0.025, 0.0125, 0.00625]:
        capacity = 4 * math.pi * radius / (1 - radius / 3)
        soft = partial_waves(radius, hard=False)
        hard = partial_waves(radius, hard=True)
        errors = []
        for angle in range(181):
            theta = math.radians(angle)
            arg = 2 * radius * math.sin(theta / 2)
            prediction = capacity * (math.sin(arg) / arg if arg else 1)
            errors.append(abs(angular_value(soft, math.cos(theta)) - prediction))
        print(f"a={radius:.5f} Re Fsoft(d)/c={sum(soft).real / capacity:.8f} "
              f"max angular error/c²={max(errors) / capacity**2:.8f} "
              f"Re Fhard(d)/a³={sum(hard).real / radius**3:.8f}")
