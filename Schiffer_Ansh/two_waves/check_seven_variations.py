"""Algebra illustrations for seven-local-variations-of-the-gap.md. Python 3."""
from itertools import product
from math import prod


def evaluate(roots, x):
    return prod(x-y for y in roots)


def check_rank(h):
    # The two linear forms correspond to polynomials of degree h-1.
    points = list(range(-h+1, h))
    for i in points:
        rest = [x for x in points if x != i]
        row = [evaluate(rest[:h-1], x)*evaluate(rest[h-1:], x) for x in points]
        assert sum(bool(y) for y in row) == 1 and row[points.index(i)] != 0
    # First and last rows of g*g^t give the 2h-1 monomials used here.
    assert {i+j for i in [0, h-1] for j in range(h)} == set(range(2*h-1))


def check_hankel(h):
    # All nonempty supports, including non-real coefficients.
    q = h-3
    for bits in range(1, 128):
        a = [0]*(2*h-1)
        for i in range(7):
            if bits & (1 << i):
                a[h-4+i] = (i-3) + 1j
        j = next(i for i, c in enumerate(a) if c)
        if j >= h:
            a.reverse()
            j = next(i for i, c in enumerate(a) if c)
        assert q <= j+1 <= h
        # Reversed columns yield a triangular block with nonzero diagonal.
        assert a[j] != 0
        assert all(a[r+j-c] == 0 for r in range(j+1) for c in range(r+1, j+1))


def check_split(h):
    q = h-3
    # Hilbert function for seven homogeneous parameters of degree q.
    coeffs = [1]
    for _ in range(7):
        new = [0]*(len(coeffs)+q-1)
        for i, c in enumerate(coeffs):
            for j in range(q):
                new[i+j] += c
        coeffs = new
    assert sum(coeffs) == q**7
    assert len(coeffs) == 7*(q-1)+1
    # Diagonal toy polynomial system G_i = product_{j=0}^{q-1}(z_i-j).
    if q <= 3:
        assert sum(1 for point in product(range(q), repeat=7)
                   if all(evaluate(range(q), x) == 0 for x in point)) == q**7


if __name__ == "__main__":
    for size in range(4, 23):
        check_rank(size)
        check_hankel(size)
        check_split(size)
    print("Patch interpolation and", 19*127, "central antidiagonal supports passed.")
    print("Degree counts for h = 4,...,22 and small split systems passed.")
