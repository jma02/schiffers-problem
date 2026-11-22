"""Check the disk shape derivative for a cos(2 theta) normal perturbation."""

from math import cos, factorial, log, pi, tau


EULER_GAMMA = 0.5772156649015328606


def bessel_j(order, x):
    term = (x / 2) ** order / factorial(order)
    result = term
    for j in range(1, 36):
        term *= -(x * x / 4) / (j * (order + j))
        result += term
    return result


def hankel_table(x, count):
    log_factor = log(x / 2) + EULER_GAMMA
    y0 = log_factor * bessel_j(0, x)
    y1 = log_factor * bessel_j(1, x) - bessel_j(0, x) / x
    term = 1
    harmonic_sum = 0
    for j in range(1, 36):
        harmonic_sum += 1 / j
        term *= -(x * x / 4) / (j * j)
        y0 -= harmonic_sum * term
        y1 += 2 * j * harmonic_sum * term / x
    y = [2 * y0 / pi, 2 * y1 / pi]
    for order in range(1, count):
        y.append(2 * order * y[-1] / x - y[-2])
    return [complex(bessel_j(m, x), y[m]) for m in range(count + 1)]


def disk_derivative(k, orders):
    hankel = hankel_table(k, orders)
    flux = [-(2j / pi) * (1j**m) / h for m, h in enumerate(hankel)]
    # Far pattern divided by the fundamental-solution far constant.
    back = -tau * sum(
        (1 if m == 0 else 2) * 1j**m * bessel_j(m, k) * q
        for m, q in enumerate(flux)
    )
    squared_flux_mode = sum(
        flux[abs(m)] * flux[abs(2 - m)]
        for m in range(-orders, orders + 1)
        if abs(2 - m) <= orders
    )
    derivative = -tau * squared_flux_mode
    intensity_derivative = 2 * (back.conjugate() * derivative).real

    # Verify the convolution with independent periodic quadrature of q(theta)^2.
    quadrature = 0j
    for j in range(256):
        angle = tau * j / 256
        value = flux[0] + 2 * sum(
            flux[m] * cos(m * angle) for m in range(1, orders + 1)
        )
        quadrature -= tau * cos(2 * angle) * value**2 / 256
    return intensity_derivative, derivative, quadrature


if __name__ == "__main__":
    print("k         shape derivative of |F/a|^2      ratio to -8 pi^2 k^2/L")
    for k in (0.20, 0.05, 0.01, 0.001, 0.00001):
        slope, shape_derivative, quadrature = disk_derivative(k, 16)
        low_order, _, _ = disk_derivative(k, 10)
        assert abs(slope - low_order) < 1e-12 * max(abs(slope), 1e-16)
        assert abs(shape_derivative - quadrature) < 3e-15
        leading = -8 * pi**2 * k**2 / (log(2 / k) - EULER_GAMMA)
        print(f"{k:<10.5g}{slope:<32.12g}{slope / leading:.9g}")
