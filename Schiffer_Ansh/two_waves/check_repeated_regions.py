"""Exact tests of algebraic steps, not simulated scattering data."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def rank(matrix, p):
    a = [list(row) for row in matrix]
    r = 0
    for col in range(len(a[0])):
        pivot = next((i for i in range(r, len(a)) if a[i][col] % p), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        inv = pow(a[r][col], -1, p)
        for i in range(r+1, len(a)):
            mult = a[i][col]*inv % p
            a[i] = [(v-mult*w) % p for v, w in zip(a[i], a[r])]
        r += 1
    return r


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def check_ranks():
    # Model the two patterns by independent finite exponential sums.
    # Finite field rank is a lower bound on rational rank.
    zero = (0, 0)
    lattice = list(product(range(3), repeat=2))
    trials = 0
    for m in range(2, 8):
        for T in combinations(lattice, m):
            differences = Counter(sub(a, b) for a in T for b in T if a != b)
            v, r = differences.most_common(1)[0]
            assert 4*m-2*r >= 2*m+2
            first = {zero: 1, (0, 1): -1, (2, 1): 3}
            second = {(1, 0): 1, (0, 1): -2, (1, 2): 3}
            for j, (F, G) in enumerate([
                    ({zero: 1}, {v: 1}), (first, second),
                    (first, {add(a, v): b for a, b in first.items()})]):
                rows = [{add(a, t): b for a, b in H.items()}
                        for H in (F, G) for t in T]
                basis = sorted(set().union(*rows))
                matrix = [[row.get(a, 0) for a in basis] for row in rows]
                dim = rank(matrix, 10007)
                assert dim >= 2*m-r
                if j != 1:
                    assert dim == 2*m-r
                trials += 1
    print(trials, "ranks over F_10007 including equality cases")


def check_center():
    # Mock patterns F_d(theta)=exp(ik(d-theta).center).
    # Compare phases exactly without evaluating any exponentials.
    center = (5, -2)
    pair = [(1, 0), (-1, 0)]
    unit = [(1, 0), (0, 1), (Fraction(3, 5), Fraction(4, 5)),
            (Fraction(-5, 13), Fraction(12, 13))]
    trials = 0
    for signs in product((-1, 1), repeat=2):
        def Q(x):
            return (signs[0]*x[0], signs[1]*x[1])
        t = sub(center, Q(center))
        for theta, d in product(unit, pair):
            assert Q(d) in pair
            assert dot(sub(Q(d), theta), center) == (
                dot(sub(Q(theta), d), t)+dot(sub(d, Q(theta)), center))
            trials += 1
        for z in product(range(-3, 8), repeat=2):
            # Axis samples give a positive definite quadratic part.
            v = sub(z, center)
            value = sum(dot(v, v)-dot(v, theta)**2 for theta in unit[:2])
            assert (value == 0) == (z == center)
            shifted = sub(add(Q(z), t), center)
            assert dot(shifted, shifted) == value
    print(trials, "covariance phases and four centered orthogonal maps checked")


if __name__ == "__main__":
    check_ranks()
    check_center()
