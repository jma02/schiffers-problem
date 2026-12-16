"""Finite checks for entire-gap-solutions-and-unrestricted-arrays.md. Python standard library only."""
from cmath import exp
from itertools import combinations, product
from math import cos, sin


def reverse(p):
    # Indices 0,1 are opposite. So are 2,3.
    return [p[j ^ 1].conjugate() for j in range(len(p))]


def add(p, q):
    return [x+y for x, y in zip(p, q)]


def pair(p, v):
    return sum(x.conjugate()*y for x, y in zip(p, v))


def check_support():
    checks = 0
    for i, j in combinations(range(4), 2):
        for a, b in product((0, 1, 2+1j, -1j, -3), repeat=2):
            p = [0j]*4
            p[i], p[j] = a, b
            mu = add(p, reverse(p))
            assert reverse(mu) == mu
            assert pair(mu, mu).real <= 4*pair(p, p).real
            if (i ^ 1) != j:
                assert mu[i] == a and mu[j] == b
            for z in (1+1j, -2+3j):
                v = [z, z.conjugate(), 1j*z, -1j*z.conjugate()]
                assert reverse(v) == v
                assert 2*pair(p, v).real == pair(mu, v)
                checks += 1
    # A large purely imaginary incident combination can be invisible in mu.
    p = [2+1j, 3, 0, 0]
    for n in (1, 100, 100000):
        q = add(p, [n*1j, n*1j, 0, 0])
        assert add(p, reverse(p)) == add(q, reverse(q))
    print(checks, "support and conjugate-pairing checks passed")


def check_tangential_data():
    k = 2.1
    points = [(cos(a), sin(a)) for a in (0, 0.2, 1.7)]
    points.append((-1.0, 0.0))
    checks = 0
    for a, b in combinations(points, 2):
        for angle in (0.31, 1.14, 3.51, 4.81):
            tangent = (-sin(angle), cos(angle))
            u, v = (1j*k*sum(x*y for x, y in zip(tangent, d)) for d in (a, b))
            assert abs(u-v) > 1e-4
            x, y = (2-1j)*exp(1j*angle), -exp(-3j*angle)
            val, derivative = x+y, u*x+v*y
            assert abs((derivative-v*val)/(u-v)-x) < 1e-10
            assert abs((derivative-u*val)/(v-u)-y) < 1e-10
            checks += 1
    print(checks, "supporting-point inversions passed")


if __name__ == "__main__":
    check_support()
    check_tangential_data()
