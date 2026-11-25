"""Check the growing Kelvin phase of the N=5,9 soft-normalized hard modal sum."""

import cmath
import math


def regular_factor(nu, radius):
    term = total = 1.0
    for j in range(1, 100):
        term *= -radius**2 / (4 * j * (nu + j))
        total += term
        if abs(term) < 1e-17 * abs(total):
            break
    return total


def hankel_factors(radius, max_index):
    # Index m stands for cylindrical order m+1/2.
    first = cmath.exp(1j * radius)
    values = [first, (1 - 1j * radius) * first]
    for m in range(1, max_index):
        nu = m + 0.5
        values.append(values[m] - radius**2 * values[m - 1] / (4 * nu * (nu - 1)))
    return values


def modal_field(p, a, r, b):
    alpha = p - 0.5
    w1 = b + cmath.sqrt(b**2 - 1)
    w = w1 if abs(w1) >= 1 else 1 / w1
    z = 1j * a**2 * w / (2 * r)
    count = math.ceil(abs(z) + 14 * math.sqrt(abs(z) + 1) + 30)
    h_a = hankel_factors(a, count + p)
    h_r = hankel_factors(r, count + p)
    weighted_power = cmath.exp(-z)
    previous_angular = 0
    angular = 1
    ratio = 0j
    for n in range(count):
        nu = n + alpha
        index = n + p - 1
        j0 = regular_factor(nu, a)
        j1 = regular_factor(nu + 1, a)
        numerator = n * j0 - a**2 * j1 / (2 * (nu + 1))
        denominator = -(nu + alpha) * h_a[index] + a**2 * h_a[index - 1] / (2 * (nu - 1))
        radial = -numerator * h_r[index] / denominator
        ratio += radial * angular * weighted_power
        correction = n * (n + 2 * alpha - 1) / ((n + alpha) * (n + alpha - 1))
        previous_angular, angular = angular, 2 * b * angular / w - correction * previous_angular / w**2
        weighted_power *= z / (n + 1)
    scattered = (a / r) ** (2 * alpha) * cmath.exp(z) * ratio
    return cmath.exp(1j * r * b) + scattered, ratio


def check(p, a, r, magnitude, phase):
    z = magnitude * cmath.exp(1j * phase)
    w = 2 * r * z / (1j * a**2)
    b = (w + 1 / w) / 2
    s = r * b
    _, ratio = modal_field(p, a, r, b)
    step = 1e-5 / magnitude

    def independent(radius, axial):
        return modal_field(p, a, radius, axial / radius)[0]

    u_r = (independent(r * (1 + step), s) - independent(r * (1 - step), s)) / (2 * r * step)
    u_s = (independent(r, s * (1 + step)) - independent(r, s * (1 - step))) / (2 * s * step)
    slope = (b * u_r + u_s) / (u_r + b * u_s)
    return abs(ratio - 1), abs(slope / b - 2)


if __name__ == "__main__":
    for p in (2, 4):
        for magnitude in (24, 48, 96, 160):
            errors = check(p, 1.2, 0.32 + 0.14j, magnitude, 0.25)
            print(f"N={2*p+1} |Z|={magnitude:3d} amplitude error={errors[0]:.5g} "
                  f"slope error={errors[1]:.5g}")
