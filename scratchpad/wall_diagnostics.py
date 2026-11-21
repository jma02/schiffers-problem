"""Stress tests for the countable-fiber and planar wall arguments. NumPy/SciPy."""

from fractions import Fraction
from math import factorial

import numpy as np
from scipy.optimize import brentq
from scipy.special import jv, jvp, yv, yvp


def quantifier_test():
    # Analytic and reciprocal, but not a physical scattering kernel.
    def p(s, t):
        return (t - 1) * (t - s)

    def pattern(s, sign, incidence, observation):
        return s + sign * p(s, incidence) * p(s, -observation)

    obs = Fraction(1, 7)
    for s in (Fraction(-2, 3), Fraction(0), Fraction(1, 2)):
        for t in (Fraction(1), s):
            assert pattern(s, 1, t, obs) == pattern(s, -1, t, obs)
        good = Fraction(2, 5)
        assert pattern(s, 1, good, obs) != pattern(s, -1, good, obs)
        assert pattern(s, 1, good, obs) == pattern(s, 1, -obs, -good)
    print("Toy: reciprocal, two candidates per first pattern; no universal second direction.")


def two_lines(n):
    # Even Bessel mode: the exact wall is Y=0. Sample the putative second line Y=1.
    x = np.array([0, 0.07, 0.12, 0.25, 0.63, 1, 1.4])
    r, theta = np.hypot(x, 1), np.arctan2(1, x)
    target = -n * ((x + 1j)**(n - 1)).imag
    errors = []
    for h in (0.12, 0.04, 0.01):
        grad = (2**n * factorial(n) / h**(n - 1)) * (
            jvp(n, h * r) * np.sin(theta) * np.cos(n * theta)
            - n * jv(n, h * r) * np.cos(theta) * np.sin(n * theta) / (h * r)
        )
        errors.append(np.max(abs(grad - target)) / np.max(abs(target)))
    print(f"Lines, n={n}: errors {[f'{v:.2e}' for v in errors]}, "
          f"center {grad[0]:.3g}, max {max(abs(grad)):.3g}")
    assert errors[2] < errors[1] < errors[0] and errors[2] < 3e-5
    if n % 2:
        assert abs(grad[0]) < 1e-12 and max(abs(grad)) > 1


def hard_circle(k, cutoff):
    # Physical unit hard disk, incident along +x; normalize by the Bessel Wronskian.
    n = np.arange(cutoff + 1)
    c = 2j / (np.pi * k * (jvp(n, k) + 1j * yvp(n, k)))
    a = np.where(n == 0, 1, 2) * 1j**n * c
    t = np.linspace(0, 2 * np.pi, 1024, endpoint=False)
    phase = n[:, None] * t
    u = a @ np.cos(phase)
    du = -(n * a) @ np.sin(phase)
    w = (u.conjugate() * du).imag
    wind = np.angle(np.roll(u, -1) * u.conjugate()).sum() / (2 * np.pi)
    return np.array([min(abs(u)), wind, min(w), max(w)])


def winding_control():
    disk = hard_circle(8.2, 35)
    np.testing.assert_allclose(disk, hard_circle(8.2, 48), atol=1e-12)
    print(f"Hard disk, plane wave k=8.2: min sampled |u|={disk[0]:.6f}, winding={disk[1]:.6f}, "
          f"Wronskian range [{disk[2]:.4f},{disk[3]:.4f}]")
    assert disk[0] > 0.05 and abs(disk[1]) < 1e-10 and disk[2] < -1 < disk[3]

    # A vortex can have exactly the limiting trace weight on a hard wall,
    # but still has nonzero Jacobian just off that wall.
    n, k = 2, 2.0
    det = jv(n, k) * yvp(n, k) - jvp(n, k) * yv(n, k)

    def radial(r):
        value = (yvp(n, k) * jv(n, k * r) - jvp(n, k) * yv(n, k * r)) / det
        deriv = k * (yvp(n, k) * jvp(n, k * r) - jvp(n, k) * yvp(n, k * r)) / det
        return value, deriv

    jac = lambda r: n * np.prod(radial(r)) / r
    second = brentq(lambda r: radial(r)[1], 2.0, 3.5)
    ratios = [jac(1 + h) / h**2 for h in (0.01, 0.005, 0.0025)]
    print(f"Tuned vortex: winding {n}, second hard circle {second:.9f}, "
          f"J(1+h)/h^2={[f'{v:.5f}' for v in ratios]}")
    assert abs(radial(1)[1]) < 1e-12 and abs(radial(second)[1]) < 1e-12
    assert abs(ratios[-1] + n * k**2) < 0.1


if __name__ == "__main__":
    quantifier_test()
    for order in (2, 3, 6, 9):
        two_lines(order)
    winding_control()
