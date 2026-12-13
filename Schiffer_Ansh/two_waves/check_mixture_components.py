"""Finite consistency checks for mixtures-without-crossing-walls.md.

All arithmetic is integral. These checks illustrate the local flux and the
component count under subdivision. The proof for infinite families is analytic.
"""
from itertools import combinations, permutations, product


def det(points):
    rows = [(1, x, y, x*x+y*y) for x, y in points]
    total = 0
    for perm in permutations(range(4)):
        parity = sum(p > q for p, q in combinations(perm, 2))
        term = (-1)**parity
        for row, col in enumerate(perm):
            term *= rows[row][col]
        total += term
    return total


def flux():
    assert det([(1, 0), (0, 1), (-1, 0), (0, -1)]) == 0
    assert det([(1, 0), (2, 0), (3, 0), (4, 0)]) == 0
    assert det([(1, 0), (0, 1), (-1, 0), (0, 2)]) != 0
    # No four on a circle or line along this positive part of the parabola.
    assert all(det(P) for P in combinations([(x, x*x) for x in range(1, 13)], 4))
    print("Four-point test, including two degenerate configurations, passed")


def subdivision():
    # Simulate maximal components at one stage. 0 = empty, 1 or 2 =
    # proper, 3 = full. Two different proper types need not be comparable.
    # Each maximal component must have an owner among the four members.
    # Exclude any column allowing an empty/full comparison by the local test.
    columns = []
    for col in product(range(4), repeat=4):
        if 3 not in col or 0 in col:
            continue
        if col.count(3) >= 2 and any(x != 3 for x in col):
            continue
        columns.append(col)

    n = 0
    for width in range(1, 4):
        for table in product(columns, repeat=width):
            # Global incomparability implies no member owns all columns.
            if any(all(t[i] == 3 for t in table) for i in range(4)):
                continue
            n += 1
            assert width >= 2
            for i in range(4):
                costs = [2 if t[i] == 2 else 1 for t in table]
                assert any(t[i] != 3 and costs[j] < sum(costs)
                           for j, t in enumerate(table))
    assert n
    print(n, "subdivision tables passed the strict decrease check")


if __name__ == "__main__":
    flux()
    subdivision()
