"""Finite harmonic check for the isolated oriented column in angular-orbits.md."""

import cmath
import math


def odd_factorial(n):
    return math.prod(range(n, 0, -2))


def spherical_j(degree, x):
    term = x ** degree / odd_factorial(2 * degree + 1)
    terms = [term]
    for m in range(1, 11):
        term *= -x * x / (2 * m * (2 * degree + 2 * m + 1))
        terms.append(term)
    return math.fsum(terms)


def det(a, b):
    return (a.conjugate() * b).imag


def check(x):
    y0 = -math.cos(x) / x
    y1 = -math.cos(x) / x**2 - math.sin(x) / x
    y2 = 3 * y1 / x - y0
    hankel = [complex(spherical_j(l, x), y) for l, y in enumerate((y0, y1, y2))]
    multipliers = [-h.conjugate() / h for h in hankel]
    lines = [1j ** l * cmath.exp(-0.5j * cmath.phase(s))
             for l, s in enumerate(multipliers)]
    a, b, c = lines
    coefficients = [a * det(-b, c) / det(a, c), b, c * det(a, -b) / det(a, c)]

    def h(z):
        return coefficients[0] + coefficients[1] * z + coefficients[2] * (3 * z**2 - 1) / 2

    # Spherical harmonics sqrt(2l+1) P_l have unit norm in normalized area.
    v = [z / math.sqrt(2 * l + 1) for l, z in enumerate(coefficients)]
    norm2 = sum(abs(z) ** 2 for z in v)
    strength = (cmath.exp(0.7j) - 1) / norm2
    matrix = [[multipliers[i] * (int(i == j) + strength * v[i] * v[j].conjugate())
               for j in range(3)] for i in range(3)]
    unitary_error = max(abs(sum(matrix[k][i].conjugate() * matrix[k][j] for k in range(3))
                            - int(i == j)) for i in range(3) for j in range(3))
    reciprocity_error = max(abs(matrix[i][j] - (-1) ** (i+j) * matrix[j][i])
                            for i in range(3) for j in range(3))
    other_root = -1 - 2 * coefficients[1] / (3 * coefficients[2])
    return abs(h(1)), abs(h(-1)), other_root.imag, unitary_error, reciprocity_error


if __name__ == '__main__':
    print('ka       |h(1)|        |h(-1)|   Im(second root)   unitarity      reciprocity')
    for x in (0.01, 0.04, 0.08):
        zero, antipode, imaginary, unitary, reciprocal = check(x)
        print(f'{x:.2f}   {zero:12.3e}   {antipode:10.6f}   {imaginary:14.8g}   '
              f'{unitary:10.3e}   {reciprocal:10.3e}')
        assert zero < 1e-12 and abs(antipode - 2) < 1e-12
        assert abs(imaginary) > x / 2 and max(unitary, reciprocal) < 1e-12
