"""First shape derivative for a chiral Bessel wave plus a traveling plane wave."""

import cmath
import ctypes
import ctypes.util
import math
import sys


def load_bessel(name):
    if sys.platform == "win32":
        function = getattr(ctypes.CDLL("msvcrt"), "_" + name)
    else:
        function = getattr(ctypes.CDLL(ctypes.util.find_library("m")), name)
    function.argtypes = [ctypes.c_int, ctypes.c_double]
    function.restype = ctypes.c_double
    return function


jn, yn = load_bessel("jn"), load_bessel("yn")
a, b = 3.8317059702075125, 7.015586669815619
n, cutoff = 1, 26
qa, qb = jn(0, a), jn(0, b)


def hankel(j, r):
    return complex(jn(abs(j), r), yn(abs(j), r))


def plane(j, r):
    return 1j ** abs(j) * jn(abs(j), r)


def propagation(j):
    return hankel(j, b) / hankel(j, a)


def mismatch(j):
    return plane(j, b) - propagation(j) * plane(j, a)


g, h = {0: 0j}, {0: 0j}
for m in range(1, cutoff + 1):
    upper, lower = n + m, n - m
    diff = propagation(upper) - propagation(lower).conjugate()
    g[m] = (mismatch(upper) - mismatch(lower).conjugate()) / (qa * diff)
    h[m] = (qa * propagation(upper) * g[m] - mismatch(upper)) / qb
    g[-m], h[-m] = g[m].conjugate(), h[m].conjugate()

outgoing = {
    j: (-plane(j, a) - qa * g[j - n]) / hankel(j, a)
    for j in range(n - cutoff, n + cutoff + 1)
}


def wall_residual(radius, heights, epsilon):
    result = 0.0
    for index in range(192):
        theta = index * 2 * math.pi / 192
        r = radius + epsilon * sum(
            (c * cmath.exp(1j * m * theta)).real for m, c in heights.items()
        )
        correction = sum(
            c * hankel(j, r) * cmath.exp(1j * j * theta)
            for j, c in outgoing.items()
        )
        field = jn(n, r) * cmath.exp(1j * n * theta) + epsilon * (
            cmath.exp(1j * r * math.cos(theta)) + correction
        )
        result = max(result, abs(field))
    return result


if __name__ == "__main__":
    print("epsilon    inner / epsilon**2     outer / epsilon**2")
    for epsilon in (0.001, 0.0005, 0.00025, 0.000125, 0.0000625, 0.00003125):
        inner = wall_residual(a, g, epsilon) / epsilon**2
        outer = wall_residual(b, h, epsilon) / epsilon**2
        print(f"{epsilon:.6f}   {inner:.9f}            {outer:.9f}")
