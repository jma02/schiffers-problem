"""Check the immersion of the Fourier template library and its abstract countertest."""

import cmath
import math


def template_tangents(scale, angle, alpha, reflection):
    orders = (0, 2, 4, 6, 8)
    coefficients = (1, 0.10, reflection * 0.03j, 0.02 * math.cos(alpha), 0.02 * math.sin(alpha))
    alpha_derivatives = (0, 0, 0, -0.02 * math.sin(alpha), 0.02 * math.cos(alpha))
    phases = [cmath.exp(1j * order * angle) for order in orders]
    scale_tangent = [v * phase for v, phase in zip(coefficients, phases)]
    orientation_tangent = [1j * m * scale * v for m, v in zip(orders, scale_tangent)]
    template_tangent = [scale * v * phase for v, phase in zip(alpha_derivatives, phases)]
    return scale_tangent, orientation_tangent, template_tangent


def gram_volume(tangents):
    gram = [[sum((a.conjugate() * b).real for a, b in zip(s, t)) for t in tangents] for s in tangents]
    a, b, c = gram[0]
    _, d, e = gram[1]
    _, _, f = gram[2]
    return a * (d * f - e * e) - b * (b * f - c * e) + c * (b * e - c * d)


def countertest(scale, azimuth):
    angle = azimuth + scale
    u = scale - 3 - 0.5 * math.cos(angle)
    return math.cos(angle), math.sin(angle), u * u, u * u * u - u


def main():
    count = 0
    min_determinant = math.inf
    max_residual = 0.0
    for j in range(36):
        angle = 2 * math.pi * j / 36
        center = 3 + 0.5 * math.cos(angle)
        low = countertest(center - 1, angle - (center - 1))
        high = countertest(center + 1, angle - (center + 1))
        max_residual = max(max_residual, max(abs(a - b) for a, b in zip(low, high)))
        for k in range(48):
            alpha = 2 * math.pi * k / 48
            for sign in [-1, 1]:
                for scale in [0.5, 1, 2]:
                    tangents = template_tangents(scale, angle, alpha, sign)
                    min_determinant = min(min_determinant, gram_volume(tangents))
                    count += 1
    assert min_determinant > 1e-7
    assert max_residual < 1e-12
    print(f"{count} local template tests, smallest Gram determinant {min_determinant:.12g}")
    print(f"36 twisted double-point pairs, largest residual {max_residual:.4g}")


if __name__ == "__main__":
    main()
