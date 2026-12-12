"""Numerical checks of (8), (12) and (13) in two-zeros-at-an-essential-end.md.

Run with Python 3 and NumPy. These check signs and endpoint errors.
The proof of the estimates and the theorem does not use quadrature.
"""

import numpy as np
from numpy.polynomial.legendre import leggauss


nodes, weights = leggauss(160)
c = 0.23


def segment(a, b, func):
    return (b - a) * np.dot(weights, func((a + b + (b - a) * nodes) / 2)) / 2


def transfer():
    # V_xy = -N^2 V. Keep a nonzero terminal term to test its sign.
    N, z, Y = 3, 0.19 - 0.72j, 0.12 + 0.28j
    r = -0.3 + 1.4j

    def field(x, y):
        return np.exp(r * x - N**2 * y / r)

    def horizontal(y):
        return segment(c, 1, lambda x: np.exp(-N*z*x + N*y/z) * r * field(x, y))

    def vertical(x):
        return N/z * segment(0, Y, lambda y: np.exp(N*y/z) * field(x, y))

    rhs = horizontal(Y) + np.exp(-N*z*c)*vertical(c) - np.exp(-N*z)*vertical(1)
    error = abs(rhs - horizontal(0))
    print(f"Transfer identity residual {error:.3g}")
    assert error < 1e-12


def inversion():
    # A function that has a logarithmic jump away from this rectangle.
    # Only the local inversion with vertical corrections is tested here.
    def f(v):
        return np.log(v) * np.exp((1.1 - 0.7j) * v)

    depth = 0.31
    points = (0.43, 0.58, 0.72)
    for N in [20, 40, 80, 120]:
        plain, corrected = [], []
        for x in points:
            raw = segment(c, 1, lambda v: N/np.pi * np.sinc(N*(x-v)/np.pi) * f(v))

            def edge(s, sign):
                return segment(s, s-sign*1j*depth, lambda v:
                               np.exp(sign*1j*N*(x-v))*f(v)/(x-v)) / (2j*np.pi)

            value = raw - edge(c, 1) + edge(1, 1) + edge(c, -1) - edge(1, -1)
            plain.append(abs(raw - f(x)))
            corrected.append(abs(value - f(x)))
        print(f"N={N:3d}  raw {max(plain):.3g}  corrected {max(corrected):.3g}")
        bound = (1-c) * np.sqrt(1+depth**2) / depth * np.exp(1.1 + 0.7*depth)
        # Bound the two omitted horizontal segments by their lengths
        # times the sup of |f| exp(-N*depth) / (2 pi depth).
        bound *= (abs(np.log(c)) + np.pi/2) * np.exp(-N*depth) / np.pi
        assert max(corrected) < bound + 1e-12


if __name__ == "__main__":
    transfer()
    inversion()
