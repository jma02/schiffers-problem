"""Exact finite checks of the chord obstruction for varying mixtures."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
import cmath


def direction(u, v):
    delta = tuple(x-y for x, y in zip(u, v))
    a = next(x for x in delta if x)
    return tuple(Q(x, a) for x in delta)


def classes(points):
    result = defaultdict(list)
    for a, b in combinations(points, 2):
        result[direction(a, b)].append((a, b))
    for pairs in result.values():
        assert len(set(p for e in pairs for p in e)) == 2*len(pairs)
    return result


def point(t):
    return Q(1-t*t, 1+t*t), Q(2*t, 1+t*t)


def test_counts():
    # Rational circle parametrization, a regular octahedron, and the cube.
    a = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    examples = [([point(i) for i in (0, 1, 3, 9)], 1),
                ([(1, 0), (0, 1), (-1, 0), (0, -1)], 2),
                (a, 2), (list(product((-1, 1), repeat=3)), 4)]
    for pts, s in examples:
        assert len(set(sum(x*x for x in p) for p in pts)) == 1
        assert max(map(len, classes(pts).values())) == s
    print('Maximum parallel pairs for four examples: 1, 2, 2, 4')


def plane_tests():
    # Many equal-length directions with unequal parallel chord lengths.
    pts = [point(t) for t in range(-7, 8) if t]
    pairs = classes(pts)[(0, 1)]
    assert len(pairs) == 7
    error = 0
    for a, b in pairs:
        for t, x in product((0, Q(-3, 7), Q(9, 13)), range(-10, 11)):
            k = 1.37
            p = cmath.exp(1j*k*float(a[0]*x+a[1]*t))
            q = cmath.exp(1j*k*float(b[0]*x+b[1]*t))
            phase = cmath.exp(1j*k*float((a[1]-b[1])*t))
            error = max(error, abs(p-phase*q))
    assert error < 1e-13
    print('Seven independent mixtures on three translated lines, max error', error)


def laurent_tests():
    # Integer spherical supports with dependencies. Eliminate one endpoint
    # per edge direction. The residue cannot be a multiple of the binomial.
    pts = sorted((x, y) for x, y in product(range(-25, 26), repeat=2)
                 if x*x+y*y == 625)
    omega = tuple(25*x for x in point(47))
    all_pts = [omega]+pts
    assert max(map(len, classes(pts).values())) == max(map(len, classes(all_pts).values()))
    seen = 0
    for key, edges in classes(all_pts).items():
        remove = {b for a, b in edges}
        assert omega not in remove and len(remove) == len(edges)
        remaining = [u for u in all_pts if u not in remove]
        projections = {key[0]*u[1]-key[1]*u[0] for u in remaining}
        assert len(projections) == len(remaining)
        # Each surviving exponent is alone in its parallel lattice coset.
        seen += 1
    print(len(pts), 'lattice directions,', seen, 'edge directions tested')


if __name__ == '__main__':
    test_counts()
    plane_tests()
    laurent_tests()
