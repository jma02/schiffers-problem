"""Exact checks of the coefficient count in (8)-(9). Python standard library."""
from collections import Counter
from fractions import Fraction
from itertools import product


def rank(rows):
    basis = {}
    for row in rows:
        x = [Fraction(a) for a in row]
        for i, a in enumerate(x):
            if not a:
                continue
            if i in basis:
                x = [c-a*b for c, b in zip(x, basis[i])]
            else:
                basis[i] = [c/a for c in x]
                break
    return len(basis)


def shift(x, y, sign):
    return tuple(a+sign*b for a, b in zip(x, y))


def count(T, sign, p, q):
    # sign -1 is local radiation, +1 is global relations.
    rows = {}
    for i, s in enumerate(T):
        for j, t in enumerate(T):
            v = shift(s, t, sign)
            row = rows.setdefault(v, [0]*(2*len(T)))
            row[j] += p[i]
            row[len(T)+j] += q[i]
    return 2*len(T) - rank(rows.values())


def check(T, expected_r):
    m = len(T)
    diff = Counter(shift(s, t, -1) for s, t in product(T, repeat=2) if s != t)
    r = max(diff.values())
    assert r == expected_r
    i, j = next((i, j) for i, s in enumerate(T) for j, t in enumerate(T)
                if s != t and diff[shift(s, t, -1)] == r)
    p = [int(index == i) for index in range(m)]
    q = [int(index == j) for index in range(m)]
    # The pure coefficient bound can be attained by monomials.
    # This is not a construction of matching scattering solutions.
    for sign in (-1, 1):
        assert count(T, sign, p, q) == r
    tried = 0
    for trial in range(1, 21):
        p = [((trial+1)*(n+1)) % 7-3 for n in range(m)]
        q = [((trial+2)*(n*n+1)) % 11-5 for n in range(m)]
        if rank([p, q]) < 2:
            continue
        for sign in (-1, 1):
            assert count(T, sign, p, q) <= r
            tried += 1
    assert tried > 0
    print("m =", m, "r =", r, "gap bound =", 4*m-2*r,
          "interior threshold =", 4*(m-r), "mixed checks =", tried)


if __name__ == "__main__":
    check([(0, 0), (1, 0)], 1)
    check([(0, 0), (1, 0), (0, 1)], 1)
    check([(j, j*j) for j in range(6)], 1)
    check([(j, 0) for j in range(8)], 7)
    check(list(product(range(3), range(2))), 4)
