"""Explore the intensity-only count on two exact Helmholtz fields in r<7."""
import math
import numpy as np


def bessel_integer_order(x, order):
    term = (x/2)**order / math.factorial(order)
    result = term.copy()
    for j in range(1, 46):
        term *= -x*x / (4*j*(j+order))
        result += term
    return result


def negative_pivots(diagonal, off_diagonal):
    pivot = diagonal[0]
    count = int(pivot < 0)
    for i in range(1, len(diagonal)):
        if abs(pivot) < 1e-23:
            raise ArithmeticError("Unresolved discrete Sturm pivot")
        pivot = diagonal[i] - off_diagonal[i - 1] ** 2 / pivot
        count += int(pivot < 0)
    return count


def count(cells, epsilon, order):
    radius = 7.0
    width = radius / cells
    edges = width * np.arange(cells + 1, dtype=float)
    centers = (edges[:-1] + edges[1:]) / 2

    def intensity(r):
        return bessel_integer_order(r, order)**2

    face_weight = (intensity(edges) + epsilon) ** 2 * edges / width
    face_weight[-1] *= 2
    mass = (intensity(centers) + epsilon) * centers * width
    angular = (intensity(centers) + epsilon) ** 2 * width / centers
    diagonal = face_weight[:-1] + face_weight[1:] - 2 * epsilon * mass

    modes = []
    for m in range(math.ceil(math.sqrt(2) * radius)):
        modes.append(negative_pivots(diagonal + m*m*angular, -face_weight[1:-1]))
    return modes[0] + 2*sum(modes[1:]), modes


if __name__ == "__main__":
    for order in (0, 2):
        print(f"J_{order}(r) exp(i{order} theta)")
        for eps in (5, 1, .3, .1, .03, .01, .003, .001, .0003, .0001):
            output = [count(n, eps, order) for n in (512, 1024, 2048)]
            print(f"{eps:7g}", [n for n, _ in output], output[-1][1])
