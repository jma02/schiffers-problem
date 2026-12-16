"""Exact finite checks for operator-rank-for-prescribed-matches.md.
Only the Python standard library is needed. All complex data here are
Gaussian integers of small magnitude, exactly representable as complex.
"""
from itertools import product


def conj(v):
    return tuple(x.conjugate() for x in v)


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def mul(c, x):
    return tuple(c * a for a in x)


def first(x):
    return x[1], x[0]


def second(x):
    return 1j * x[0], -1j * x[1]


def diff(x):
    return sub(first(x), second(x))


def adj(x):
    return conj(diff(conj(x)))


def comm(x):
    return sub(adj(diff(x)), diff(adj(x)))


def check_unitaries():
    # J is ordinary conjugation in this basis. The two unitaries
    # coincide on the line spanned by v. Their adjoints agree on Jv.
    v = (1, 1j)
    w = conj(v)
    assert diff(v) == adj(w) == (0, 0)
    assert first(v) == second(v) == mul(1j, w)
    assert comm(v) == mul(-4, v) and comm(w) == mul(4, w)
    assert adj(v) != (0, 0) and diff(w) != (0, 0)
    for x in product([0, 1, 1j, 1 - 1j, -2], repeat=2):
        for unitary in (first, second):
            assert conj(unitary(conj(unitary(x)))) == x
        assert comm(conj(x)) == mul(-1, conj(comm(x)))
    print("Unitary reversal, complementary kernels and both signs verified.")


def times_factor(p):
    return {i: p.get(i - 1, 0) - p.get(i, 0)
            for i in range(min(p), max(p) + 2)}


def divide(p):
    q = {}
    for i in range(min(p), max(p)):
        q[i] = q.get(i - 1, 0) - p[i]
    assert times_factor(q) == p
    return q


def check_intervals():
    count = 0
    for r in range(1, 11):
        for lo, hi in ((0, r - 1), (-r, -1), (-r, r - 1)):
            for power in range(1, hi - lo + 1):
                for sign in (-1, 1):
                    q = {i: sign ** (i - lo) * (i - lo + 1)
                         for i in range(lo, hi - power + 1)}
                    assert sum(q.values()) != 0
                    p = q
                    for _ in range(power):
                        p = times_factor(p)
                    assert (min(p), max(p)) == (lo, hi)
                    for _ in range(power):
                        assert sum(p.values()) == 0
                        p = divide(p)
                        assert lo <= min(p) <= max(p) <= hi
                    assert p == q
                    count += 1
    print(count, "Laurent support and multiplicity checks passed.")


if __name__ == "__main__":
    check_unitaries()
    check_intervals()
