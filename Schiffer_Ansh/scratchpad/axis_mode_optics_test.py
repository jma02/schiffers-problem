"""Single-column mode optical tests for a displaced sound-soft sphere."""

from math import cos, factorial, pi, sin, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss, legval


def soft_sphere(k, radius, degree):
    x = k * radius
    y = [-cos(x) / x, -cos(x) / x**2 - sin(x) / x]
    for ell in range(1, degree):
        y.append((2 * ell + 1) * y[-1] / x - y[-2])
    coefficients = []
    for ell in range(degree + 1):
        double_factorial = factorial(2 * ell + 1) // (2**ell * factorial(ell))
        term = x**ell / double_factorial
        j = term
        for p in range(1, 24):
            term *= -(x*x) / (2 * p * (2 * ell + 2 * p + 1))
            j += term
        coefficients.append(1j * (2 * ell + 1) * j / (k * (j + 1j*y[ell])))
    return coefficients


def modal_defects(k, a, displacement, trial, coefficients):
    latitude, weights = leggauss(48)
    phi = np.linspace(0, 2*pi, 128, endpoint=False)
    b = sqrt(1-a*a)

    def coefficients_at(z):
        z = np.asarray(z)[:, None]
        s = np.sqrt(1-z*z)
        x, y = s*np.cos(phi), s*np.sin(phi)
        dx, dy = np.asarray(trial) - np.asarray(displacement)
        phase = np.exp(1j*k*(dx*(x-b)+dy*y))
        angular = phase * legval(a*z + b*x, coefficients)
        return np.fft.fft(angular, axis=1) / len(phi)

    modes = coefficients_at(latitude)
    forward = coefficients_at([a])[0]
    norms = k * 0.5 * np.sum(weights[:, None] * abs(modes)**2, axis=0)
    return forward.imag[:5] - norms[:5], norms[:5]


def main():
    k, radius, a = 1.7, 1.0, 0.53
    displacement = (0.35, -0.28)
    coefficients = soft_sphere(k, radius, 18)
    exact, norms = modal_defects(k, a, displacement, displacement, coefficients)
    wrong, _ = modal_defects(k, a, displacement, (0.0, 0.0), coefficients)
    assert max(abs(exact)) < 1e-13 and min(norms) > 0
    assert max(abs(wrong)) > 1e-3
    print("Maximum true-axis deviation", f"{max(abs(exact)):.3g}")
    print("Maximum displaced-axis deviation", f"{max(abs(wrong)):.3g}")
    print("Smallest tested positive mode", f"{min(norms):.3g}")


if __name__ == "__main__":
    main()
