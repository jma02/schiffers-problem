"""Exact finite algebra checks for angular directions and their collisions."""
from fractions import Fraction
from itertools import product
from math import comb, factorial


def leading_terms():
    # Leading monomials in two tangent variables are unisolvent on the
    # corresponding integer simplex. Check by modular Gaussian elimination.
    prime = 10007
    for order in range(1, 12):
        grid = [(i, j) for i in range(order+1) for j in range(order+1-i)]
        matrix = [[x**i*y**j*pow(factorial(i)*factorial(j), -1, prime) % prime
                   for i, j in grid] for x, y in grid]
        for j in range(len(grid)):
            k = next(i for i in range(j, len(grid)) if matrix[i][j] % prime)
            matrix[k], matrix[j] = matrix[j], matrix[k]
            inv = pow(matrix[j][j], -1, prime)
            for i in range(j+1, len(grid)):
                s = matrix[i][j]*inv % prime
                matrix[i] = [(a-s*b) % prime for a, b in zip(matrix[i], matrix[j])]
    print("Tangent Taylor matrices through degree 11 checked")


def projected_order():
    # A model with F(x,y)=(x+y^2,x^2,xy,y^3,xy^2,x^2 y,x^3).
    # Degree two fails modulo degree one. On x=-y^2 the true order is 3.
    images = [[0], [1, 0], [2, 3, 1], [4, 5, 6, 7]]
    span = set()
    for order, row in enumerate(images):
        if all(i and i not in span for i in row) and len(set(row)) == len(row):
            break
        span.update(row)
    assert order == 3
    for j in range(1, 20):
        y = Fraction(1, 2**j)
        x = -y*y
        F = (x+y*y, x*x, x*y, y**3, x*y*y, x*x*y, x**3)
        assert 2*y**6 <= sum(t*t for t in F) <= 4*y**6
    print("Model with a curved approach of order three checked")


def multiply(poly, a):
    # Ascending coefficients of (X-a)poly(X).
    return [v-a*w for v, w in zip([0]+poly, poly+[0])]


def collisions():
    # Rational unit directions d(t), coefficients of a finite difference
    # of order q. E(t,x)=exp(i d(t).x), k=1. Strip the powers of i.
    count = 0
    for q, eps in product(range(1, 6), (Fraction(1, 20), Fraction(1, 500))):
        t = [j*eps for j in range(q+1)]
        frequencies = [((1-x*x)/(1+x*x), 2*x/(1+x*x)) for x in t]
        weights = [(-1)**(q-j)*comb(q, j)/eps**q for j in range(q+1)]
        assert sum(weights) == 0 and max(map(abs, weights)) >= 20**q
        for v in ((1, 0), (0, 1), (2, -3)):
            p = [x*v[0]+y*v[1] for x, y in frequencies]
            poly = [1]
            for a in p:
                poly = multiply(poly, a)
            moments = [sum(b*a**j for a, b in zip(p, weights)) for j in range(22)]
            for j in range(len(moments)-len(poly)+1):
                assert sum(c*moments[j+l] for l, c in enumerate(poly)) == 0
                count += 1
    print(count, "coordinate and oblique recurrences checked with rational data")


def budgets():
    allowed = []
    for n in range(1, 5):
        for degrees in product(range(4), repeat=n):
            if 2*sum(x+1 for x in degrees) <= 5:
                allowed.append(degrees)
    assert allowed == [(0,), (1,), (0, 0)]
    print("Opposite frequency budgets up to five checked")


if __name__ == "__main__":
    leading_terms()
    projected_order()
    collisions()
    budgets()
