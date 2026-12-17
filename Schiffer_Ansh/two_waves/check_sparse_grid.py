"""Finite checks for field-bounds-on-positive-area-sets.md. Standard library."""
from functools import lru_cache
from math import exp, log, sqrt, fsum


@lru_cache(None)
def trees(d):
    if d == 0:
        return [(0,)]
    smaller = trees(d-1)
    return [(0,)] + [tuple(q+1 for q in a+b) for a in smaller for b in smaller]


def traversal():
    count = 0
    for a in trees(4):
        for b in trees(3):
            for leaves in (a+b, b[::-1]+a[::-1]):
                x = 0
                ascent = 0
                prev = 0
                for d in leaves:
                    step = 1 << (4-d)
                    assert x % step == 0
                    if d < prev:
                        ascent += prev-d
                    x += step
                    prev = d
                assert x == 32
                assert ascent+prev <= 2*(len(leaves)-2)
                count += 1
    print("Ordered two-root traversals:", count)


def weights():
    for n in (1, 3, 10, 100, 10**5):
        h = 1/(8*n)
        radii = [exp(-k/3.) for k in range(6, 340)]
        M = fsum(1/log(exp(2)+1/r) for r in radii)
        small = fsum(1/log(exp(2)+h/r) for r in radii)
        assert h*h*small <= 2*h*h*M+fsum(radii)
        for r in radii:
            if r <= h*h:
                assert log(exp(2)+1/r) <= 2*log(exp(2)+h/r)
            t = h
            j = 0
            while r < t/100:
                assert log(exp(2)+h/r) <= (4+j)*log(t/r)
                t /= 2
                j += 1
    print("Two-scale bounds for 5 meshes and 334 radii each")


def intersections():
    # All parameters in a single cell. The nearest endpoints can lie
    # on either of its sides. Bounding distance by 1 suffices.
    for i in range(51):
        for j in range(51):
            x, y = i/50, j/50
            a, b = min(x, 1-x), min(y, 1-y)
            assert sqrt(a*a+b*b)+1 <= 2
    # Even if every missing or refined line targets the same outer eighth.
    for n in range(64, 20000):
        assert n//8 > 2*(n//1000)
    # At least rho/2 of cells have density >=rho/2, at most 3 xi lost.
    for i in range(1, 101):
        rho = i/100
        xi = min(rho/101, 1/1001)
        assert rho/2 > 3*xi
    print("Turns and row/column counts checked")


if __name__ == "__main__":
    traversal()
    weights()
    intersections()
