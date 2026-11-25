"""Deterministic checks of the estimates in hard-disk.md. Uses the system math library."""

import ctypes
import ctypes.util
import math
import sys


def load_function(name):
    if sys.platform == "win32":
        library = ctypes.CDLL("msvcrt")
        name = "_" + name
    else:
        library = ctypes.CDLL(ctypes.util.find_library("m"))
    function = getattr(library, name)
    function.argtypes = [ctypes.c_int, ctypes.c_double]
    function.restype = ctypes.c_double
    return function


j = load_function("jn")
y = load_function("yn")


def derivative(function, n, t):
    if n == 0:
        return -function(1, t)
    return (function(n - 1, t) - function(n + 1, t)) / 2


def q(n, x):
    return derivative(j, n, x) / derivative(y, n, x)


def radial_term(n, x, radius):
    a_prime = derivative(j, n, radius) - q(n, x) * derivative(y, n, radius)
    return a_prime / (1 - 1j * q(n, x))


def quadrupole_ratio(x, radius):
    return -2 * radial_term(2, x, radius).real / radial_term(0, x, radius).real


def boundary_scattered_majorant(x, degree):
    summands = []
    for n in range(degree + 1):
        j_prime = derivative(j, n, x)
        h_prime = complex(j_prime, derivative(y, n, x))
        term = abs(j_prime * complex(j(n, x), y(n, x)) / h_prime)
        summands.append(term if n == 0 else 2 * term)
    return math.fsum(summands)


def determinant_on_ray(x, radius, degree):
    radial = radial_term(0, x, radius)
    axial = 0j
    for n in range(1, degree + 1):
        if n % 2 == 0:
            radial += 2 * radial_term(n, x, radius)
        else:
            q_n = q(n, x)
            value = (j(n, radius) - q_n * y(n, radius)) / (1 - 1j * q_n)
            axial += (2j * n / radius) * value
    return radial.real * axial.imag - radial.imag * axial.real


if __name__ == "__main__":
    print("x        H<=24      min ratio        positive det samples/99")
    for x in (0.02, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3):
        ratios = [quadrupole_ratio(x, x * j / 100) for j in range(1, 100)]
        signs = [determinant_on_ray(x, x * j / 100, 24) for j in range(1, 100)]
        print(f"{x:4.2f}  {boundary_scattered_majorant(x, 24):10.6f}"
              f"  {min(ratios):13.6f}  {sum(value >= 0 for value in signs):9}")
        if x <= 0.25:
            assert min(ratios) > 1.25 and max(signs) < 0
            assert boundary_scattered_majorant(x, 24) < 0.44
