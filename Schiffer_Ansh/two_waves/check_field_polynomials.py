"""Exact checks for polynomials-of-the-four-real-fields.md. Python 3."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def minus(u, v):
    return tuple(a-b for a, b in zip(u, v))


def linear(p, u, q, v):
    return tuple(p*x+q*y for x, y in zip(u, v))


def norm2(u):
    return sum(x*x for x in u)


def candidates(S, M):
    """List (9) in any dimension, pruning by the unit-length bounds."""
    delta = {minus(u, v) for u, v in product(S, repeat=2)}
    rows = []
    for i in range(-2*M, 2*M+1):
        for j in range(-2*M, 2*M+1):
            if not (0 < abs(i)+abs(j) <= 2*M):
                continue
            for d in delta:
                if (abs(i)-abs(j))**2 <= norm2(d) <= (abs(i)+abs(j))**2:
                    rows.append((i, j, d))
    result = set()
    for (p, q, d), (r, s, e) in combinations(rows, 2):
        det = p*s-q*r
        if not det:
            continue
        a = linear(Q(s, det), d, Q(-q, det), e)
        b = linear(Q(-r, det), d, Q(p, det), e)
        assert linear(p, a, q, b) == d
        assert linear(r, a, s, b) == e
        if a != b and norm2(a) == norm2(b) == 1:
            result.add((a, b))
    return result


def check_lists():
    O, a, b = (0, 0), (1, 0), (Q(3, 5), Q(4, 5))
    assert not candidates([O], 4)
    small = [O, (Q(99, 100), 0), (Q(1, 2), Q(1, 2))]
    assert max(norm2(minus(x, y)) for x, y in product(small, repeat=2)) < 1
    assert not candidates(small, 4)
    axes = candidates([O, (2, 0)], 2)
    assert axes == {(a, (-1, 0)), ((-1, 0), a)}
    assert (a, b) in candidates([O, a, b], 1)
    assert (a, b) in candidates([O, linear(2, a, -1, b), linear(1, a, 2, b)], 2)
    # Exact equilateral triangle in R^4 with rational vertices.
    x, y, z = (1, 0, 0, 0), (Q(1, 2),)*4, (0,)*4
    assert norm2(minus(x, y)) == 1
    assert (x, y) in candidates([z, x, y], 1)
    print("frequency lists, including diameters 0, below 1, and 1, passed")


def matvec(T, v):
    return [sum(a*b for a, b in zip(row, v)) for row in T]


def cross(v, w):
    return tuple(v[i]*w[j]-v[j]*w[i] for i, j in [(1, 2), (2, 0), (0, 1)])


def check_projections():
    # Test every rank-three coordinate projection, and three less special maps.
    maps = [[row for j, row in enumerate(
        [[int(i == k) for i in range(4)] for k in range(4)]) if j != drop]
        for drop in range(4)]
    maps += [[[1, 2, 0, 0], [0, 1, 0, 0], [1, 2, 1, 1]],
             [[1, 0, 1, 0], [0, 1, 0, 1], [1, 2, 3, 4]],
             [[1, 0, 0, 1], [0, 0, 1, 0], [0, 1, 0, 0]]]
    for T in maps:
        normals = []
        for r in range(-18, 19):
            v = matvec(T, [1, r, 0, 0])
            w = matvec(T, [0, 0, 1, r])
            c = cross(v, w)
            if any(c):
                assert all(any(cross(c, n)) for n in normals)
                normals.append(c)
        assert len(normals) >= 36
    print("projected planes passed for", len(maps), "quotients")


def multiply(z, w):
    x, y = z
    a, b = w
    return x*a-y*b, x*b+y*a


def power(z, n):
    p = (1, 0)
    for _ in range(n):
        p = multiply(p, z)
    return p


def check_phase():
    for z in [(3, 4), (5, -12), (7, 24), (1, 1)]:
        for m, n in [(1, 20), (2, 7), (3, 11)]:
            x, y = power(z, m)
            a, b = power(z, n)
            assert multiply(power((2*x, 2*y), n), power((-3*a, 3*b), m))[1] == 0
    # A nonzero degree-21 polynomial, independent of the model identities.
    assert multiply(power((1, 0), 20), (0, -1))[1] != 0
    assert comb(21+4, 4) == 12650
    print("phase identities and degree-21 monomial count passed")


if __name__ == "__main__":
    check_lists()
    check_projections()
    check_phase()
