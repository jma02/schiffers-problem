"""Independent triangle-moment check for the measured polygon sheet formulas."""

from math import comb, factorial
import numpy as np


def signed_triangle_moment(a, b, order, conjugate_order):
    determinant = a.real * b.imag - a.imag * b.real
    result = 0j
    for j in range(order + 1):
        for ell in range(conjugate_order + 1):
            coefficient = (comb(order, j) * comb(conjugate_order, ell)
                           * factorial(j + ell)
                           * factorial(order + conjugate_order - j - ell)
                           / factorial(order + conjugate_order + 2))
            result += (coefficient * a**j * b**(order - j)
                       * a.conjugate()**ell
                       * b.conjugate()**(conjugate_order - ell))
    return determinant * result


def recover(cycles, density, frequency, height):
    edges = [(cycle[j], cycle[(j + 1) % len(cycle)])
             for cycle in cycles for j in range(len(cycle))]
    vertices = [edge[0] for edge in edges]
    count = len(vertices)

    def moment(order, conjugate_order=0):
        return density * sum(signed_triangle_moment(a, b, order, conjugate_order)
                             for a, b in edges)

    phase = np.exp(-1j * frequency * height)
    angular_value = phase * moment(0)
    angular_laplacian = phase * (
        2j * frequency * height * moment(0) - frequency**2 * moment(1, 1))
    computed_height = (angular_laplacian / angular_value).imag / (2 * frequency)
    assert abs(computed_height - height) < 1e-12

    powers = [0j if j < 2 else 2j * j * (j - 1) * moment(j - 2)
              for j in range(2 * count)]
    hankel = np.array([[powers[i + j] for j in range(count)] for i in range(count)])
    recurrence = np.linalg.solve(hankel, -np.array(powers[count:]))
    recovered = np.roots([1, *recurrence[::-1]])
    vandermonde = np.array([[z**j for z in recovered] for j in range(count)])
    first = np.linalg.solve(vandermonde, powers[:count])
    second_powers = []
    for j in range(count):
        first_term = (j * np.sum(first * np.conjugate(recovered) * recovered**(j - 1))
                      if j else 0j)
        second_term = (2j * j * (j - 1) * (j - 2) * moment(j - 3, 1)
                       if j >= 3 else 0j)
        second_powers.append(first_term - second_term)
    second = np.linalg.solve(vandermonde, second_powers)

    maximum_error = 0.0
    for point, first_weight, second_weight in zip(recovered, first, second):
        original = min(vertices, key=lambda v: abs(v - point))
        sums = second_weight / first_weight
        difference = (np.sign(density) * first_weight / abs(first_weight)
                      * np.sqrt(max(0.0, 4.0 - abs(sums)**2)))
        recovered_lines = [(sums - difference) / 2, (sums + difference) / 2]
        incident = [a for a, b in edges if b == original]
        incident += [b for a, b in edges if a == original]
        actual_lines = [(endpoint - original).conjugate() / (endpoint - original)
                        for endpoint in incident]
        maximum_error = max(maximum_error, abs(point - original),
                            *(abs(v - w) for v, w in zip(recovered_lines, actual_lines)))
    assert maximum_error < 1e-6
    return maximum_error


if __name__ == "__main__":
    cases = [
        [[-.9-.8j, .9-.8j, .9-.15j, -.1-.15j, -.1+.8j, -.9+.8j]],
        [[-.93-.79j, 1.04-.74j, .92+.94j, -.87+.83j],
         [-.4-.19j, -.03+.51j, .48-.22j]],
        [[-1-.7j, -.2-.7j, -.2+.5j, -1+.5j],
         [.1-.7j, 1-.7j, 1+.3j, .1+.3j]],
    ]
    for index, case in enumerate(cases):
        error = recover(case, (-1)**index * 1.7, 2.9, 4.7)
        print(f"case {index + 1}: largest corner or directed-line error {error:.3e}")
