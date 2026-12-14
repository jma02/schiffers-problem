"""Finite arithmetic examples for mixtures-near-a-rough-limit.md."""
from fractions import Fraction as Q
from itertools import product
from math import prod


def check_product():
    # G(z) = (z^2-y)(z-3). At y=0 two roots coincide.
    # a(z)=z+2, b(z)=1. Compute via power sums and Newton's identities.
    for m in range(11):
        root = Q(m, 12)
        y = root**2
        for t in range(-8, 9):
            u = t+2
            s1 = 2*u + (u+3)
            s2 = 2*(u*u+y)+(u+3)**2
            s3 = 2*(u**3+3*u*y)+(u+3)**3
            e2 = (s1*s1-s2)/2
            value = (e2*s1-s1*s2+s3)/3
            assert value == prod(u+z for z in (root, -root, 3))
            assert value == (u*u-y)*(u+3)
            if t == 1:
                assert value != 0
    print("product tests", 11*17)


def check_cutoff():
    grid = range(-2, 3)
    count = 0
    for n in range(1, 5):
        rows = list(product(grid, repeat=n))
        for a, b in product(rows, repeat=2):
            ma = max(map(abs, a))
            mb = max(map(abs, b))
            # Discrete L2 and difference estimates for the maximum.
            assert ma**2 <= sum(x*x for x in a)
            assert (ma-mb)**2 <= sum((x-y)**2 for x, y in zip(a, b))
            if sum(x != 0 for x in a) <= 1:
                assert abs(sum(a)) <= ma
            count += 1
    print("maximum tests", count)


if __name__ == "__main__":
    check_product()
    check_cutoff()
