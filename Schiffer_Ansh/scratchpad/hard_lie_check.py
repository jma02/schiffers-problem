"""Compare integrability for one translated monopole and two separated ones."""

import cmath
import math


def determinant(x, y, z):
    return sum(
        x[i] * (y[(i + 1) % 3] * z[(i + 2) % 3]
                - y[(i + 2) % 3] * z[(i + 1) % 3])
        for i in range(3)
    )


def bracket_scalar(point, sources):
    plane = cmath.exp(1j * point[2])
    gradient = [0j, 0j, 1j * plane]
    hessian = [[0j for _ in range(3)] for _ in range(3)]
    hessian[2][2] = -plane
    for center, strength in sources:
        delta = [v - a for v, a in zip(point, center)]
        r = math.hypot(*delta)
        normal = [v / r for v in delta]
        value = strength * cmath.exp(1j * r) / r
        first = value * (1j - 1 / r)
        second = value * (-1 - 2j / r + 2 / r**2)
        for i in range(3):
            gradient[i] += first * normal[i]
            for j in range(3):
                hessian[i][j] += (
                    (second - first / r) * normal[i] * normal[j]
                    + (first / r if i == j else 0)
                )
    x = [v.real for v in gradient]
    y = [v.imag for v in gradient]
    bracket = [
        sum(hessian[i][j].imag * x[j] - hessian[i][j].real * y[j]
            for j in range(3))
        for i in range(3)
    ]
    return determinant(x, y, bracket)


if __name__ == "__main__":
    points = [(1.4, 1.3, 1.1), (-0.8, 2.4, 0.37), (2.0, 1.0, -1.0)]
    one = [((0.7, 0.0, 0.0), 1.0)]
    two = one + [((-0.7, 0.0, 0.0), 0.7j)]
    translated = [bracket_scalar(p, one) for p in points]
    interference = [bracket_scalar(p, two) for p in points]
    print("One translated monopole:", translated)
    print("Two separated monopoles:", interference)
    assert max(map(abs, translated)) < 1e-14
    assert max(map(abs, interference)) > 1e-3
