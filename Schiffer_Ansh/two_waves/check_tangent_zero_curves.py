"""Finite checks for tangent-zero-curves-at-infinity.md. Standard library."""
from fractions import Fraction as Q
from math import cos, pi


def primitive(v):
    w = [x / (j+1) for j, x in enumerate(v)]
    return [-sum(w)] + w


def degree(v):
    return [j*x for j, x in enumerate(v)]


def check_commutator():
    for n in range(42):
        f = [Q(0)]*n + [Q(1)]
        a, b, c = degree(primitive(f)), primitive(degree(f)), primitive(f)
        assert [x-y-z for x, y, z in zip(a, b, c)] == [Q(1)] + [0]*(n+1)


def check_order():
    # With no forcing, the numerator of q' equals -2 times
    # the variance times the fourth power of the norm.
    for n in range(1, 35):
        mass = [(j+1)**2 for j in range(n+1)]
        norm = sum(mass)
        first = sum(j*x for j, x in enumerate(mass))
        second = sum(j*j*x for j, x in enumerate(mass))
        q = Q(first, norm)
        variance = sum(x*(j-q)**2 for j, x in enumerate(mass))/norm
        assert -2*second*norm + 2*first**2 == -2*variance*norm**2
        half = Q(2*n+1, 2)
        assert min((half-j)**2 for j in range(n+3)) == Q(1, 4)


def check_example():
    delta = Q(1, 100000)
    for r in (Q(1, 4), Q(1, 2), Q(2, 3), Q(4, 5)):
        c = (r+1/r)/2

        def g(z):
            return z + delta*(z+r)*(z+1/r)*(z+c)

        def gp(z):
            return 1 + delta*(3*(z+c)**2 + 1-c**2)

        assert g(-r) == -r and g(-1/r) == -1/r
        assert gp(-r) == gp(-1/r) > 0
        assert -1/r < g(-1) < -1
        assert gp(-c) > 0
        assert -gp(-1/r)/(r*r*gp(-r)) == -1/r**2
        for j in range(121):
            x = cos(pi*j/120)
            assert 2*(c+x)**2 > 0
        # The two analytic maps are not identical on this interval.
        assert g(-1) != 1/g(-1)


if __name__ == "__main__":
    check_commutator()
    check_order()
    check_example()
    print("42 primitive identities, 34 order tests, 4 rational geometries passed")
