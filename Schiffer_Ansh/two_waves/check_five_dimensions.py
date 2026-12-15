"""Finite checks for the dimension-five finiteness proof.

None of the finite tests replaces the PDE proof.
"""
from fractions import Fraction
from itertools import combinations, product


def dimensions():
    for h in (4, 5, 6):
        spaces = [set(v) for v in combinations(range(h), 4)]
        minimum_pair = min(len(i & j) for i, j in product(spaces, repeat=2))
        minimum_three = min(len(i & j & l)
                            for i, j, l in product(spaces, repeat=3))
        assert minimum_pair == 8-h and minimum_three == 12-2*h
        print(h, "dimensions, smallest coordinate intersections:",
              minimum_pair, minimum_three)
    # At h=6 two four-spaces can intersect in a plane meeting
    # each of the first space's two wave planes only at zero.
    # A=span(e1,...,e4), B=span(e1+e3,e2+e4,e5,e6),
    # C=span(e1-e3,e2-e4,e5,e6). Check A intersect B intersect C = 0
    # and the lack of an individual wave in A intersect B over F_5.
    a, b, c = set(), set(), set()
    for x, y, z, w in product(range(5), repeat=4):
        a.add((x, y, z, w, 0, 0))
        b.add((x, y, x, y, z, w))
        c.add((x, y, -x % 5, -y % 5, z, w))
    assert len(a & b) == 25 and len(a & b & c) == 1
    for v in a & b:
        assert v == (0,)*6 or (any(v[:2]) and any(v[2:4]))


def directions():
    # Rational points on the unit sphere in dimension three.
    points = {(0, 0, -1)}
    for i, j in product(range(-3, 4), repeat=2):
        r = i*i+j*j
        points.add(tuple(Fraction(x, 1+r) for x in (2*i, 2*j, 1-r)))
    assert all(sum(t*t for t in d) == 1 for d in points)
    count = 0
    for a, b, c in combinations(points, 3):
        u = [x-y for x, y in zip(b, a)]
        v = [x-y for x, y in zip(c, a)]
        assert any(u[i]*v[j] != u[j]*v[i]
                   for i, j in combinations(range(3), 2))
        count += 1
    print(count, "lifted direction triples independent over the rationals")


def majority():
    # Two model cubes with four equal subcells in each. A discrete
    # function supported on an open difference must make at least one
    # strict majority if its deviation energy is below half its norm.
    tests = 0
    for f in product((-1, 0, 1), repeat=8):
        mass = sum(x*x for x in f)
        projection4 = sum(sum(q)**2 for q in (f[:4], f[4:]))
        if 4*mass-projection4 >= 2*mass:
            continue
        assert max(sum(x != 0 for x in q) for q in (f[:4], f[4:])) > 2
        tests += 1
    assert tests > 0
    print(tests, "nontrivial majority tests")
    # Enumerate every strict inclusion and nonnested pair of subcell sets.
    def majority_list(mask):
        return {j for j in (0, 1) if ((mask >> (4*j)) & 15).bit_count() > 2}
    for a, b in product(range(256), repeat=2):
        if majority_list(a & ~b):
            assert majority_list(a) - majority_list(b)
            if b & ~a == 0:
                assert majority_list(b) < majority_list(a)


if __name__ == "__main__":
    dimensions()
    directions()
    majority()
