"""Exact disk monopole evaluations and a cusped parameter's signed-wall separation."""

import ctypes
import ctypes.util
import math
import sys


def cylinder_function(name):
    runtime = ctypes.CDLL("msvcrt" if sys.platform == "win32" else ctypes.util.find_library("m"))
    entry = getattr(runtime, ("_" if sys.platform == "win32" else "") + name)
    entry.argtypes = [ctypes.c_int, ctypes.c_double]
    entry.restype = ctypes.c_double
    return entry


j = cylinder_function("jn")
y = cylinder_function("yn")


def hankel(order, radius):
    return complex(j(order, radius), y(order, radius))


def monopole(radius):
    return -j(0, radius) / hankel(0, radius)


def cusp_separation(offset):
    x = math.sin(offset / 2) ** 2
    return x * math.sin(offset)


def main():
    radius = 0.2
    delta = 0.02
    for s in [-0.25, -0.01, 0.0, 0.01, 0.25]:
        p = math.acos(1 - max(s, 0))
        library_radius = radius + delta * (1 - math.cos(p))
        trial_radius = radius + delta * s
        residual = abs(monopole(trial_radius) - monopole(library_radius))
        print(f"s={s:+.2f}  folded disk monopole difference {residual:.10g}")
        assert residual > 1e-5 if s < 0 else residual < 1e-14

    for h in [0.1, 0.05, 0.025, 0.0125]:
        ratio = cusp_separation(h) / cusp_separation(h / 2)
        print(f"h={h:g}  two cusp walls' coefficient ratio {ratio:.10f}")
        assert 7.9 < ratio < 8

    # k=1. The third outgoing cylindrical coefficient of the honest shape
    # derivative at the disk for the radial perturbation cos(3 theta).
    def disk_conormal(order):
        return 1j**order * (-2j) / (math.pi * radius * hankel(order, radius))

    third = -(disk_conormal(0) + disk_conormal(6)) / (2 * hankel(3, radius))
    print(f"|third disk far harmonic before its common normalization|={abs(third):.10g}")
    assert abs(third) > 1e-5


if __name__ == "__main__":
    main()
