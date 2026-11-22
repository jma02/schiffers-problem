"""Check the cell inequality used in soft-dense-unique-microstructures.md.

The exact arithmetic part uses actual cubes in dimensions 2, 3 and 4. The
finite-difference part independently measures the lowest Neumann-cell mode
with a small central Dirichlet patch. Its eigenvalues are numerical.
"""

from fractions import Fraction
from math import cos, pi, sqrt

import numpy as np


def exact_volume_check():
    for dimension in (2, 3, 4):
        for scale in (2, 3, 5):
            h = Fraction(1, scale**dimension)
            side = h / scale
            grain_fraction = (side / h) ** dimension
            material_volume = (1 / h) ** dimension * side**dimension
            assert grain_fraction == h
            assert material_volume == h
            assert h**2 / grain_fraction == h
            assert h**2 / (1 - grain_fraction) <= h


def grid_laplacian(count):
    one = np.diag(np.full(count, 2.0))
    one[0, 0] = one[-1, -1] = 1.0
    for point in range(count - 1):
        one[point, point + 1] = one[point + 1, point] = -1.0
    return np.kron(np.eye(count), one) + np.kron(one, np.eye(count))


def lowest_on(matrix, keep, factor):
    block = matrix[np.ix_(keep.ravel(), keep.ravel())]
    return np.linalg.eigvalsh(block)[0] * factor


def discrete_cell_check(count=29):
    matrix = grid_laplacian(count)
    first_neumann = 2 * (1 - cos(pi / count))
    coordinates = np.arange(count) - (count - 1) / 2
    x, y = np.meshgrid(coordinates, coordinates)
    print(" h       grain     fluid lower  fluid mode    solid lower   solid mode")
    for denominator in (4, 8, 16, 32, 64):
        h = 1 / denominator
        radius = count * sqrt(h / pi)
        grain = x*x + y*y <= radius*radius
        fraction = grain.mean()
        factor = (count / h) ** 2
        fluid = lowest_on(matrix, ~grain, factor)
        solid = lowest_on(matrix, grain, factor)
        lower_fluid = fraction * first_neumann * factor
        lower_solid = (1 - fraction) * first_neumann * factor
        assert fluid >= lower_fluid * (1 - 1e-9)
        assert solid >= lower_solid * (1 - 1e-9)
        print(f"1/{denominator:<4} {fraction:8.4f} {lower_fluid:12.2f}"
              f" {fluid:11.2f} {lower_solid:14.2f} {solid:12.2f}")


if __name__ == "__main__":
    exact_volume_check()
    discrete_cell_check()
