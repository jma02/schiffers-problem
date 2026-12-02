"""Exact check of the second current harmonic for one outgoing plane-wave column."""

from fractions import Fraction as F
from importlib import import_module
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
trace = import_module("162-trace")
from disk_equator import I, PI, usqrt
from disk_exterior import C, IPOW


def cross(left, right):
    return left.re * right.im - left.im * right.re


def squared_norm(z):
    return z.re.sq() + z.im.sq()


def verify():
    radius = F(47, 20)
    order = 12
    degree = 8
    multiplier = 10000
    rows = trace.bessel_rows(radius, order + 1)
    j = [I(*row[0]) for row in rows]
    y = [I(*row[1]) for row in rows]
    phase = [C(I(x), I(y)) for x, y in IPOW]
    symbol, centered_symbol, pressure = [], [], []
    for n in range(order + 1):
        d = n - radius * j[n + 1] / j[n]
        t = multiplier * (1 + F((-1) ** n, 2)) * max(0, 1 - F(n, degree + 1))
        # The denominator of i^n J / (1 + i pi t J H / 2).
        scale = I(*PI) * t * j[n] * F(1, 2)
        real = 1 - scale * y[n]
        imag = scale * j[n]
        inv = C(real, -imag) * (I(1) / (real.sq() + imag.sq()))
        pressure.append(phase[n % 4] * inv * j[n])
        symbol.append(d)
        centered_symbol.append(d + 2 * t)

    # Strict positive definiteness on the two observed real phases.
    phase_area = cross(pressure[0], pressure[1])
    assert phase_area.lo > 0 or phase_area.hi < 0

    harmonic = 2
    current = I(0)
    for n in range(-order, order - harmonic + 1):
        p, q = abs(n), abs(n + harmonic)
        current += (centered_symbol[q] - centered_symbol[p]) * cross(pressure[p], pressure[q]) * F(1, 2)
    # Every omitted product joins two unaltered incoming Fourier modes.
    # Their order difference is even, so its imaginary part vanishes.
    assert order >= degree + harmonic
    mass, energy = I(0), I(0)
    for n, f in enumerate(pressure):
        term = (1 if n == 0 else 2) * squared_norm(f)
        mass += term
        energy += (symbol[n] - symbol[0]) * term

    # d_n <= n by the positive Bessel series factors. Use J_n <= (r/2)^n/n!.
    # Both the squared tail majorant and its (n-d_0) multiple decrease
    # geometrically by at least a factor of two past the first omitted term.
    n = order + 1
    majorant = (radius / 2) ** n / factorial(n)
    assert symbol[0].hi < 0
    assert (radius / (2 * (n + 1))) ** 2 * F(n + 1, n) < F(1, 2)
    mass_upper = mass.hi + 4 * majorant**2
    energy_upper = energy.hi + 4 * (n - symbol[0].lo) * majorant**2
    upper = usqrt((symbol[harmonic] - symbol[0]).hi * mass_upper * energy_upper)
    assert current.lo > F(189, 10**6) and upper < F(12, 10**6)
    print(f"Second harmonic exceeds 0.000189. The native upper bound is below 0.000012.")
    print(f"Rounded values {float(current.lo):.10f} and {float(upper):.10f}.")


if __name__ == "__main__":
    verify()
