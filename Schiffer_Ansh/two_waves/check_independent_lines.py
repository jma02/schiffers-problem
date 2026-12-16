"""Finite algebra checks for cancellation-on-independent-lines.md.
Python standard library. No obstacle is simulated."""
from cmath import exp
from itertools import product
from math import pi


def conjugate(v):
    return tuple(x.conjugate() for x in v)


def same_line(v, w):
    return all(a * y == b * x for a, b in zip(v, w)
               for x, y in zip(v, w))


def vanishing_difference(a, b):
    if sum(x * x.conjugate() for x in a) != sum(y * y.conjugate() for y in b):
        return False
    return all(a[i] * a[j].conjugate() == b[j] * b[i].conjugate()
               for i in range(len(a)) for j in range(len(a)) if i != j)


def test_orientations():
    count = 0
    for m in (1, 2, 3):
        for v in product((0, 1, -1, 1j, 2), repeat=2*m):
            a, b = v[:m], v[m:]
            if any(x == y == 0 for x, y in zip(a, b)):
                continue
            fixed_line = same_line(v, conjugate(b + a))
            all_zero = True
            for signs in product((0, 1), repeat=m):
                p = tuple((x, y)[j] for x, y, j in zip(a, b, signs))
                q = tuple((y, x)[j] for x, y, j in zip(a, b, signs))
                if not vanishing_difference(p, q):
                    all_zero = False
                    break
            assert all_zero == fixed_line
            count += 1
    print(count, "orientation and conjugation cases passed")


def test_elimination():
    count = 0
    for angle, t in product(range(13), (0, 0.7-0.4j, 1j, -1.1+0.6j)):
        z = exp(2j * pi * angle / 13)

        def p(w):
            return exp(1j*w) + 2j*exp(-0.3j*w)

        def q(w):
            return 2*exp(-1j*w) - exp(0.3j*w)

        a, b = p(t), q(t)
        c, d = p(t.conjugate()).conjugate(), q(t.conjugate()).conjugate()
        h, h_sharp = -(z*a + b/z), -(c/z + z*d)
        assert abs((a*c - b*d) - z*(d*h - a*h_sharp)) < 1.e-12
        count += 1
    print(count, "complex evaluations of (6) passed")


def test_counts():
    # At each order q=1,...,r-1, only e scalar parameters can remain.
    # Check the lengths of the Laurent intervals and the resulting sum.
    for m, r, e in product(range(1, 7), range(1, 11), (0, 1)):
        intervals = [range(0, r), range(-r, 0)]*m
        remaining = sum(map(len, intervals))
        for q in range(1, r):
            for interval in intervals:
                assert len(range(interval.start, interval.stop-q)) == r-q
            remaining -= e
        assert remaining == 2*m*r - e*(r-1)
        if m == 2:
            assert remaining >= 3*r+1
    print("Signed interval counts passed")


if __name__ == "__main__":
    test_orientations()
    test_elimination()
    test_counts()
