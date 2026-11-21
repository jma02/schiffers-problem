"""Track the inverse sheets of z=t+b/t**p on loops about its critical values."""

import itertools

import numpy as np


def inverse_roots(z, degree, coefficient):
    polynomial = [1, -z] + [0] * (degree - 1) + [coefficient]
    return np.roots(polynomial)


def continue_sheets(points, initial, degree, coefficient):
    sheets = initial.copy()
    orderings = list(itertools.permutations(range(len(sheets))))
    worst_ratio = 0.0
    for z in points[1:]:
        roots = inverse_roots(z, degree, coefficient)
        squared_distances = np.abs(sheets[:, None] - roots[None, :]) ** 2
        order = min(
            orderings,
            key=lambda perm: sum(squared_distances[i, j] for i, j in enumerate(perm)),
        )
        roots = roots[list(order)]
        separation = min(abs(a - b) for a, b in itertools.combinations(sheets, 2))
        worst_ratio = max(worst_ratio, np.max(np.abs(sheets - roots)) / separation)
        sheets = roots
    return sheets, worst_ratio


def group_size(generators):
    identity = tuple(range(len(generators[0])))
    group, frontier = {identity}, [identity]
    while frontier:
        current = frontier.pop()
        for generator in generators:
            product = tuple(generator[i] for i in current)
            if product not in group:
                group.add(product)
                frontier.append(product)
    return len(group)


def loop_experiment(degree, steps):
    coefficient = 1 / (4 * degree)
    n = degree + 1
    critical_radius = (1 + 1 / degree) * (degree * coefficient) ** (1 / n)
    outer_radius = 3 * critical_radius
    initial = inverse_roots(outer_radius, degree, coefficient)
    turns = []
    max_ratio = 0.0
    for j in range(n):
        angle = 2 * np.pi * j / n
        direction = np.exp(1j * angle)
        center = critical_radius * direction
        radius = critical_radius / 8
        access = np.r_[
            outer_radius * np.exp(1j * np.linspace(0, angle, steps)),
            direction * np.linspace(outer_radius, critical_radius + radius, steps)[1:],
        ]
        circle = center + radius * direction * np.exp(1j * np.linspace(0, 2 * np.pi, steps))
        path = np.r_[access, circle[1:], access[-2::-1]]
        final, ratio = continue_sheets(path, initial, degree, coefficient)
        turn = tuple(int(np.argmin(abs(initial - root))) for root in final)
        assert sum(i != j for i, j in enumerate(turn)) == 2
        assert max(abs(final[i] - initial[j]) for i, j in enumerate(turn)) < 1e-8
        turns.append(turn)
        max_ratio = max(max_ratio, ratio)
    return turns, group_size(turns), max_ratio


if __name__ == "__main__":
    import math

    for degree in (2, 3):
        first = loop_experiment(degree, 90)
        refined = loop_experiment(degree, 180)
        assert first[:2] == refined[:2]
        assert first[1] == math.factorial(degree + 1)
        print(f"p={degree} group={refined[1]} max refined step/gap={refined[2]:.4f}")
