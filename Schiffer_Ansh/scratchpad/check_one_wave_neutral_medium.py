"""Independent finite-difference check of the real one-plane-wave neutral medium."""

import cmath
import math


WAVENUMBER = 2.0
AMPLITUDE = 0.0002


def phase_profile(r):
    if not 1.0 < r < 2.0:
        return 1.0, 0.0, 0.0, 0.0
    # A compact C^7 polynomial bump permits transparent analytic derivatives.
    z = 4.0 * (r - 1.0) * (2.0 - r)
    dz = 12.0 - 8.0 * r
    return (
        1.0 + AMPLITUDE * z**8,
        AMPLITUDE * 8 * z**7 * dz,
        AMPLITUDE * (56 * z**6 * dz**2 - 64 * z**7),
        AMPLITUDE * (336 * z**5 * dz**3 - 1344 * z**6 * dz),
    )


def log_density_derivatives(r):
    f, fp, fpp, fppp = phase_profile(r)
    den = f + r * fp
    num = r * fpp + 3 * fp
    dnum = r * fppp + 4 * fpp
    dden = 2 * fp + r * fpp
    return -num / den, -dnum / den + num * dden / den**2


def field(x, y):
    r = math.hypot(x, y)
    low = max(1.0, min(2.0, r))
    n = 160
    width = (2.0 - low) / n
    terms = []
    for j in range(n + 1):
        weight = 1 if j in (0, n) else 2 if j % 2 == 0 else 4
        terms.append(weight * log_density_derivatives(low + j * width)[0])
    log_b = -width * math.fsum(terms) / 3
    return cmath.exp(0.5 * log_b + 1j * WAVENUMBER * x * phase_profile(r)[0])


def contrast(x, y):
    r = math.hypot(x, y)
    if not 1.0 < r < 2.0:
        return 0.0
    f, fp, _, _ = phase_profile(r)
    b1, b2 = log_density_derivatives(r)
    amplitude_laplacian = (b2 + b1 / r) / 2 + b1**2 / 4
    grad_phase_squared = f**2 + (2 * f * fp / r + fp**2) * x**2
    return grad_phase_squared - 1 - amplitude_laplacian / WAVENUMBER**2


def run():
    samples = [(r * math.cos(t), r * math.sin(t))
               for r in (1.18, 1.36, 1.5, 1.64, 1.82)
               for t in (0.0, 0.4, 0.9, math.pi / 2)]
    values = [contrast(x, y) for x, y in samples]
    errors = []
    for h in (0.002, 0.001):
        residuals = []
        for x, y in samples:
            native = field(x, y)
            laplacian = (field(x + h, y) + field(x - h, y) + field(x, y + h)
                         + field(x, y - h) - 4 * native) / h**2
            residuals.append(abs(laplacian + WAVENUMBER**2 * (1 + contrast(x, y)) * native))
        errors.append(max(residuals))
    outside = abs(field(2.17, -0.31) - cmath.exp(1j * WAVENUMBER * 2.17))
    print(f"sampled contrast range [{min(values):.6g}, {max(values):.6g}]")
    print(f"Helmholtz residual at steps .002 and .001: {errors[0]:.6g}, {errors[1]:.6g}")
    print(f"exterior total-field error {outside:.3g}")
    assert min(values) < 0 < max(values)
    assert errors[1] < 0.3 * errors[0] and outside < 1e-14


if __name__ == "__main__":
    run()
