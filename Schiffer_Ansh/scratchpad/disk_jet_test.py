"""Deterministic check of the disk shape/frequency derivative asymptotics."""

import ctypes
import ctypes.util
import math
import sys


def bessel_functions():
    windows = sys.platform == "win32"
    library = ctypes.CDLL("msvcrt" if windows else ctypes.util.find_library("m"))
    functions = []
    for name in ("jn", "yn"):
        fn = getattr(library, ("_" if windows else "") + name)
        fn.argtypes = [ctypes.c_int, ctypes.c_double]
        fn.restype = ctypes.c_double
        functions.append(fn)
    return functions


jn, yn = bessel_functions()


def kernels(condition, index, k, cutoff):
    # Unit radius; omit the same nonzero far-field normalization from all kernels.
    orders = range(index + cutoff + 2)
    hankel = [complex(jn(m, k), yn(m, k)) for m in orders]
    traces = []
    derivatives = []
    for m in range(index + cutoff + 1):
        value = hankel[m]
        slope = m * value / k - hankel[m + 1]
        if condition == "soft":
            trace = -2j * 1j**m / (math.pi * value)
            derivative = -trace * slope / value
        else:
            trace = 2j * 1j**m / (math.pi * k * slope)
            derivative = trace * (1 - (m / k)**2) * value / slope
        traces.append(trace)
        derivatives.append(derivative)

    kernel = angular_second = frequency_first = 0j
    for m in range(-cutoff, index + cutoff + 1):
        ell = index - m
        left, right = traces[abs(ell)], traces[abs(m)]
        product = left * right
        product_first = derivatives[abs(ell)] * right + left * derivatives[abs(m)]
        factor = 1 if condition == "soft" else -ell * m - k**2
        factor_first = 0 if condition == "soft" else -2*k
        kernel += factor * product
        angular_second -= m**2 * factor * product
        frequency_first += factor * product_first + factor_first * product
    return kernel, angular_second, frequency_first


if __name__ == "__main__":
    k = 1.37
    print("wall    n   k*Kdot/(n*K)    -4*K2/(n^2*K)   relative tail change")
    for wall in ("soft", "hard"):
        for n in (16, 32, 64):
            base, angular, frequency = kernels(wall, n, k, 16)
            wider = kernels(wall, n, k, 28)
            tail = max(abs(a - b) / abs(b) for a, b in zip((base, angular, frequency), wider))
            print(f"{wall:5} {n:3}   {(k*frequency/(n*base)).real:12.8f}    "
                  f"{(-4*angular/(n*n*base)).real:12.8f}    {tail:.3g}")
