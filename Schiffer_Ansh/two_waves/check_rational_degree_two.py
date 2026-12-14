"""Finite exact checks for rational-exterior-degree-two.md.

Only algebra and finite primitive estimates are checked by this script.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def orders():
    # Logarithmic growth orders at infinity, zero, r and s, in that order.
    # The order of a pole is positive.
    variable = (1, -1, 0, 0)
    first = (1, 0, -1, 0)
    second = (1, 0, 0, -1)
    for i, j in product(range(4), repeat=2):
        for t, u in product(range(4), repeat=2):
            p1 = 2*t*variable[i]+u*(first[j]+second[j])
            p2 = t*(first[i]+second[i]-2*variable[i])-2*u*variable[j]
            ai = 2*t*(i == 0)-u*(j >= 2)
            aj = 2*u*(j == 1)-t*(i >= 2)
            direct = t*(i == 1)-u*(j == 0)
            assert p1 == ai-2*direct
            assert p2 == aj+2*direct
    # The only end pairings allowed by the saturated estimates.
    for i, j, t, u in ((0, 2, 1, 2), (0, 3, 1, 2), (1, 0, 1, 1),
                       (2, 1, 2, 1), (3, 1, 2, 1)):
        assert 2*t*variable[i]+u*(first[j]+second[j]) == 0
        assert t*(first[i]+second[i]-2*variable[i])-2*u*variable[j] == 0
    print("Logarithmic identities and the five balanced endpoint pairs passed")


def elimination():
    values = [Q(i, 7) for i in range(-13, 14) if i]
    count = 0
    for r in (Q(1, 3), Q(-2, 5), Q(11, 12)):
        s = 1/r
        for t, u in product(values, repeat=2):
            if t in (r, s) or u in (r, s):
                continue
            x = 1/t
            p1 = t**2*(u-r)*(u-s)
            p2 = (1-r*x)*(1-s*x)/u**2
            v = [1/p2, -(r+s)/p2, r*s/p2]
            a = [v[0]+r*s, v[1], v[2]-p1]
            poly = [Q(0)]*5
            for i, j in product(range(3), repeat=2):
                poly[i+j] += a[i]*a[j]
            for i in range(3):
                poly[i] -= (r+s)**2*v[i]
            assert any(poly)
            assert sum(coef*x**j for j, coef in enumerate(poly)) == 0
            count += 1
    print(count, "nontrivial polynomial eliminations passed")


def primitives():
    # Exact nested spatial primitives of Z^m with successive basepoints
    # in increasing path order, compared with the ordered simplex bound.
    for points in ((0, 1, 2, 3, 4), (1, -2, 4, -3, 3), (-3, 2, 2, 1, 0)):
        length = sum(abs(a-b) for a, b in zip(points, points[1:]))
        for m in range(8):
            poly = [Q(0)]*m+[Q(1)]
            for base in points[:-1]:
                poly = [Q(0)]+[x/(i+1) for i, x in enumerate(poly)]
                poly[0] = -sum(x*base**i for i, x in enumerate(poly))
            value = sum(x*points[-1]**i for i, x in enumerate(poly))
            n = len(points)-1
            assert abs(value)*factorial(n) <= max(map(abs, points))**m*length**n
    print("Nested primitive bounds on monotone and returning paths passed")


if __name__ == "__main__":
    orders()
    elimination()
    primitives()
