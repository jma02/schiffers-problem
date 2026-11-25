"""Check the determinant identity using Fourier samples of the wall flux."""

import cmath
import math


def flux_coefficients(p, b, alpha):
    count = 8 * (p + 1)
    angles = [2 * math.pi * j / count for j in range(count)]
    direction = cmath.exp(-1j * alpha)
    samples = []
    for theta in angles:
        t = cmath.exp(1j * theta)
        incident = (direction * (t + b / t**p)).real
        radial = (direction * (t - p * b / t**p)).real
        samples.append(incident * radial)
    return [
        sum(v * cmath.exp(-1j * m * theta) for theta, v in zip(angles, samples)) / count
        for m in range(2 * p + 1)
    ]


def compare(p, b, samples=40):
    critical_radius = (p * b) ** (1 / (p + 1))
    max_error = 0.0
    min_bracket = math.inf
    for j in range(2 * samples):
        alpha = math.pi / 2 + math.pi / (p + 1) * (j / samples - 1)
        # The unoriented critical rays twice as densely cover the odd case.
        if (p + 1) % 2 and abs(alpha - math.pi / 2) > math.pi / (2 * (p + 1)) + 1e-12:
            continue
        a, c = math.cos(alpha), math.sin(alpha)
        fourier = flux_coefficients(p, b, alpha)
        for i in range(samples):
            r = critical_radius + (1 - critical_radius) * i / samples
            hs = fourier[0].real
            htheta = 0.0
            for m, coefficient in enumerate(fourier[1:], 1):
                hs += 2 * coefficient.real * r ** (-m)
                htheta += 2 * coefficient.imag * r ** (-m)
            field = a * (r + b * r ** (-p))
            radial = r - p * b * r ** (-p)
            ys = hs - field * a * radial
            ytheta = htheta - field * c * radial
            det = ys * c * (r + 1 / r) - ytheta * a * (r - 1 / r)
            bracket = (
                1 + (p - 1) * b * r ** (1 - p)
                - p * b**2 * sum(r ** (-2 * j) for j in range(p))
                - 4 * a**2 * r**2 / (1 + r**2)
            )
            predicted = -c * (r + 1 / r) * (r**-2 - 1) * bracket / 2
            max_error = max(max_error, abs(det - predicted) / (1 + abs(predicted)))
            min_bracket = min(min_bracket, bracket)
    print(f"p={p} b={b:.3f}   scaled error {max_error:.3g}   minimum bracket {min_bracket:.6g}")
    assert max_error < 1e-10 and min_bracket > 0


if __name__ == "__main__":
    for degree, coefficient in [(2, 0.02), (2, 0.49), (3, 0.14), (4, 0.24), (5, 0.19)]:
        compare(degree, coefficient)
