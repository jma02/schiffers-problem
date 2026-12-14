"""Finite checks for two-waves-up-to-rough-walls.md (standard library).

The proofs of compactness, analytic continuation and the asymptotic
bounds are in the note. No scattering conclusion is inferred from a grid.
"""
from fractions import Fraction as Q
from itertools import product
from math import log


def angle_check():
    cases = [(Q(0), Q(1)), (Q(3, 5), Q(4, 5)), (Q(-12, 13), Q(5, 13))]
    for c, s in cases:
        assert c*c + s*s == 1
        lower = (1-abs(c))/2
        # d_1 = (1,0), d_2=(c,s), z=x+iy.
        # Sum of the two squares minus (1-|c|)|z|^2 is positive semidefinite.
        a = s*s - 1 + abs(c)
        b = -s*c
        d = 1 + c*c - 1 + abs(c)
        assert a >= 0 and d >= 0 and a*d == b*b
        for x, y in product(range(-8, 9), repeat=2):
            assert max(y*y, (c*y-s*x)**2) >= lower*(x*x+y*y)
        assert lower > 0
    assert max(0**2, (-1*0-0*1)**2) == 0  # z=1 and antipodes
    print("angle constants, including sign reversal and degeneracy, verified")


def characteristic_check():
    # Coefficients at (conjugate(w0),w0) for a real entire jump / i.
    # A vanished row on w=w0 fixes one axis, reality fixes the other.
    n = 28
    p = Q(9, 4)
    for leading in [None, 0, 2, 9]:
        data = [[Q(0) for _ in range(n)] for _ in range(n)]
        if leading is not None:
            data[leading][0] = data[0][leading] = 1
        for i, j in product(range(1, n), repeat=2):
            data[i][j] = -p*data[i-1][j-1]/(i*j)
        assert all(data[i][j] == data[j][i] for i, j in product(range(n), repeat=2))
        assert any(any(row) for row in data) == (leading is not None)
    print("mixed Taylor recursion verified through index", n-1)


def projection_check():
    # K_0 spanned by (1,2,-3). Distinct integer turns can be invisible.
    k = (1, 2, -3)

    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    def project(x):
        scale = Q(dot(k, x), dot(k, k))
        return tuple(a-scale*b for a, b in zip(x, k))

    v = (9, -11, 2)
    assert any(a.denominator > 1 for a in project(v))
    for j in (-10**9, -1, 0, 1, 10**9):
        w = tuple(a+j*b for a, b in zip(v, k))
        assert project(w) == project(v)
        assert dot(k, project(w)) == 0
    print("quotient of the winding vectors verified")


def scale_check():
    # R=exp(x). Compare ratios on the logarithmic scale to avoid overflow.
    # sqrt(R)*log(R)^2 / R^(3/4) = x^2 exp(-x/4).
    # R^(3/4) / R = exp(-x/4). Both ratios decrease for x > 8.
    for x in (100, 1000, 10000):
        assert 2*log(x) - x/4 < -x/8
        assert -x/4 < -x/8
        assert 2/x - 1/4 < 0
    print("minimum-modulus, grid and winding scales ordered")


if __name__ == "__main__":
    angle_check()
    characteristic_check()
    projection_check()
    scale_check()
