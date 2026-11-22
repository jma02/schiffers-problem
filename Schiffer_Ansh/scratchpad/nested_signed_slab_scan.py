"""Exploratory quadrature for the two signed-cut budgets of a physical soft ball."""

import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import math
import numpy as np
from flint import arb


def run(radius, order=70, nquad=120, planar=False):
    a = arb(str(radius))
    phase = np.exp(-2j * np.pi * np.arange(128) / 128)
    nodes, weights = np.polynomial.legendre.leggauss(nquad)
    coeff = []
    conormal = []
    for ell in range(order + 1):
        scale = arb(1) if planar else (arb.pi() / (2 * a)).sqrt()
        nu = arb(ell) if planar else arb(ell) + arb(1) / 2
        j = float(scale * a.bessel_j(nu))
        y = float(scale * a.bessel_y(nu))
        h = complex(j, y)
        c = ((2 - (ell == 0)) if planar else (2 * ell + 1)) * 1j**ell
        coeff.append(-c * j / h)
        wronskian = 2 / (math.pi * radius) if planar else 1 / radius**2
        conormal.append(c * -1j * wronskian / h)

    def cut(z):
        size = math.sqrt(radius**2 - z**2) / 2 if planar else (radius - abs(z)) / 2
        y = size * (1 + nodes)
        r = np.hypot(z, y) if planar else abs(z) + y
        cosine = z / r
        def cyl(order):
            return np.array([complex(float(arb(float(x)).bessel_j(order)),
                                     float(arb(float(x)).bessel_y(order))) for x in r])
        h0 = cyl(0) if planar else -1j * np.exp(1j * r) / r
        h1 = cyl(1) if planar else -np.exp(1j * r) * (1 + 1j / r) / r
        p0, p1 = np.ones_like(r), cosine
        field = np.exp(1j * z) + coeff[0] * h0 + coeff[1] * h1 * p1
        for ell in range(1, order):
            hn = (2 * ell + (0 if planar else 1)) * h1 / r - h0
            pn = 2 * cosine * p1 - p0 if planar else ((2 * ell + 1) * cosine * p1 - ell * p0) / (ell + 1)
            field += coeff[ell + 1] * hn * pn
            h0, h1 = h1, hn
            p0, p1 = p1, pn
        projected = np.maximum(0, (field[:, None] * phase).real)
        return (size * (1 if planar else r) * weights) @ projected

    grid = np.linspace(.46, min(2.7, radius - .01), 45)
    left_values = [cut(-s) for s in grid]
    right_values = [cut(s) for s in grid]
    best = (-np.inf, None)
    for i, left in enumerate(grid):
        for j, right in enumerate(grid):
            if left + right > math.pi:
                continue
            size = (left + right) / 2
            z = -left + size * (1 + nodes)
            c = math.pi / (left + right)
            evaluate = np.polynomial.chebyshev.chebval if planar else np.polynomial.legendre.legval
            q = -evaluate(z / radius, conormal)
            projected = np.maximum(0, (q[:, None] * phase).real)
            jac = radius / np.sqrt(radius**2 - z**2) if planar else radius
            lhs = (jac * size * weights * np.sin(c * (z + left))) @ projected
            rhs = c * (left_values[i] + right_values[j])
            deficits = lhs - rhs
            ind = np.argmax(deficits)
            if deficits[ind] > best[0]:
                best = (deficits[ind], (left, right, ind, lhs[ind], rhs[ind]))
    return best


if __name__ == "__main__":
    for planar in (True, False):
        for radius in (3, 3.6, 3.84, 3.9, 4, 4.5, 5, 6):
            print("planar" if planar else "3D", radius, run(radius, planar=planar), flush=True)
