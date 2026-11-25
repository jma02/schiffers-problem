"""Deterministic checks of the static eight- and six-receiver calculations."""

from fractions import Fraction

import numpy as np


def nodes(z_star, delta, epsilon):
    directions = []
    for shift, signs in (
        (0, ((1, 1), (1, -1), (-1, 1), (-1, -1))),
        (delta, ((1, 1), (1, -1), (-1, 1))),
        (-delta, ((1, 1),)),
    ):
        z = z_star + epsilon * shift
        x = np.sqrt((1 - z * z - shift) / 2)
        y = np.sqrt((1 - z * z + shift) / 2)
        directions.extend((a * x, b * y, z) for a, b in signs)
    return np.array(directions)


def dipole(matrix, incidence):
    t, weights = np.polynomial.legendre.leggauss(40)
    t = (t + 1) / 2
    matrices = np.eye(3) + t[:, None, None] ** 2 * (matrix - np.eye(3))
    density = weights / np.sqrt(np.linalg.det(matrices))
    integral = np.einsum("i,ijk->jk", density * t**2, np.linalg.inv(matrices))
    return np.sum(density) / 3 * np.linalg.solve(integral, incidence)


def candidate_tangents():
    for i in range(2):
        h = np.zeros((3, 3))
        h[i, i], h[2, 2] = 1, -1
        yield h
    for i, j in ((0, 1), (0, 2), (1, 2)):
        h = np.zeros((3, 3))
        h[i, j] = h[j, i] = 1
        yield h


if __name__ == "__main__":
    epsilon = 0.04
    z_star = 0.82
    u = nodes(z_star, 0.06, epsilon)
    x, y, z = u.T
    design = np.column_stack((np.ones(8), z, z*z, x, x*z, y, y*z, x*y))
    smallest = np.linalg.svd(design, compute_uv=False)[-1]
    assert smallest > 1e-9
    assert np.max(np.abs(z - z_star + epsilon * (x*x - y*y))) < 1e-15
    print(f"Eight-node reduced matrix smallest singular value: {smallest:.10g}")

    d = np.array([0., 0., 1.])
    azimuths = 2 * np.pi * np.arange(5) / 5
    pentagon = np.column_stack((np.cos(azimuths), np.sin(azimuths), np.zeros(5)))
    directions = np.vstack((pentagon, d))
    columns = [np.ones(6)]
    errors = []
    for h in candidate_tangents():
        step = 1e-5
        derivative = (dipole(np.eye(3) + step*h, d) - dipole(np.eye(3) - step*h, d)) / (2*step)
        errors.append(np.linalg.norm(derivative - 0.6*h@d))
        g = directions @ derivative - np.einsum("ij,jk,ik->i", directions, h, directions)/6
        assert abs(g[-1] - np.mean(g[:-1]) - 7*h[2, 2]/20) < 1e-8
        columns.append(g)
    tangent_smallest = np.linalg.svd(np.column_stack(columns), compute_uv=False)[-1]
    assert tangent_smallest > 0.1 and max(errors) < 1e-8
    print(f"Pentagon and forward tangent matrix smallest singular value: {tangent_smallest:.10g}")
    print(f"Maximum ball dipole derivative error: {max(errors):.3g}")

    for h, spacing in ((2, 524289), (7, 1000001), (24, 2000003)):
        z0 = 1 - Fraction(1, h)
        b = (1 - z0**2) / 2
        t = Fraction(1, h * spacing)
        z1 = z0 + t
        ell = (1 - z1**2) / b
        eps = t / (b * (ell - 1))
        gamma_y = ell - Fraction(1, 2)
        assert ell.denominator % 2 == 1
        assert gamma_y.denominator % 4 == 2
        assert eps < Fraction(2, spacing)
        assert (1-z1**2 - t/eps) / 2 == b / 2
        assert (1-z1**2 + t/eps) / 2 == b * gamma_y
    print("Translation designs: three exact rational parity and coordinate checks passed.")
