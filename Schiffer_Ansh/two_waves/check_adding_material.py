"""Checks of the finite-dimensional and confocal calculations."""
from fractions import Fraction as Q
from itertools import combinations


def dimensions():
    # Coordinate examples realizing the lower intersection bounds.
    count = 0
    for h in range(4, 10):
        for p in (2, 4):
            V = set(range(p))
            for s in range(h+1):
                minimum = min(len(V.intersection(Y))
                              for Y in combinations(range(h), h-s))
                assert minimum == max(0, p-s)
                count += 1
    print(count, "intersection bounds including equality tested")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def scaled(t, x):
    return tuple(t*a for a in x)


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def test_level(x, a, s):
    n = len(x)
    N = tuple(t/(b+s) for t, b in zip(x, a))
    assert dot(N, x) == 1
    grad_s = scaled(2/dot(N, N), N)
    grad_lam = sub(scaled(2, x), grad_s)
    lam = dot(x, x)-s
    assert dot(N, grad_lam) == 0
    def tensor(v):
        return tuple((dot(x, x)+b)*y-t*dot(x, v)
                     for b, t, y in zip(a, x, v))
    assert tensor(N) == scaled(lam, N)
    v = tuple(Q((i+2)**2) for i in range(n))
    assert dot(N, sub(tensor(v), scaled(lam, v))) == 0
    symbol = sum((x[i]*v[j]-x[j]*v[i])**2
                 for i, j in combinations(range(n), 2))
    assert symbol == dot(x, x)*dot(v, v)-dot(x, v)**2
    assert symbol == dot(v, tensor(v))-sum(b*y*y for b, y in zip(a, v))


def confocal():
    count = 0
    for n in range(2, 10):
        for j in range(1, 11):
            # Rational points on S^(n-1), then rescale each coordinate.
            y = [Q((i+1)*j, 17) for i in range(n-1)]
            r = dot(y, y)
            z = scaled(2/(1+r), y)+((1-r)/(1+r),)
            assert dot(z, z) == 1
            for radii in (tuple(Q(i+j) for i in range(n)),
                          tuple(Q(2+i % 2) for i in range(n)),
                          (Q(3),)*n):
                s = Q(5, 3)
                a = [b*b-s for b in radii]
                test_level(tuple(b*t for b, t in zip(radii, z)), a, s)
                count += 1
    print(count, "confocal cases in dimensions two through nine")


if __name__ == "__main__":
    dimensions()
    confocal()
