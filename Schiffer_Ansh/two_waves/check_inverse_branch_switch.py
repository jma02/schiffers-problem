"""Exact checks for switching-the-inverse-branch.md. Requires SymPy."""
from fractions import Fraction as F
import sympy as sp


def branch_test():
    t, y = sp.symbols("t y")
    f = t + (t**2 + t**(-3) + 1/(t-sp.Rational(1, 8))) / 10000
    n = 8*t**6 + 79999*t**5 - 10000*t**4 + 8*t**3 + 8*t - 1
    d = 80000*t**4 - 10000*t**3
    h = 128*t**7 + 639968*t**6 - 159998*t**5 + 9936*t**4 - 192*t**2 + 48*t - 3
    assert sp.cancel(f - n/d) == 0
    assert sp.degree(sp.gcd(n, d), t) == 0
    assert sp.degree(sp.gcd(h, d), t) == 0
    assert sp.cancel(sp.diff(f, t)).as_numer_denom()[0] == h
    res = sp.resultant(h, n-y*d, t)
    for options in ({}, {"modulus": 7}):
        poly = sp.Poly(res, y, **options)
        degree_gcd = sp.gcd(poly, poly.diff()).degree()
        assert poly.degree() == 7 and degree_gcd == 0
        print(poly.domain, "resultant degree", poly.degree(), "gcd degree", degree_gcd)


def path_test():
    lo, hi = F(49, 100), F(101, 100)
    bound = (2*hi + 3/lo**4 + 1/(lo-F(1, 8))**2)/10000
    assert bound < F(7, 1000)
    print("Upper bound on perturbation", float(bound))
    r = 10**7
    for radius in (r, 4*r):
        rel = F(10000, radius) + F(1, radius**5) + F(1, radius**2)/(radius-F(1, 8))
        assert rel < F(1, 100)
    # Compact regions fit in the sectors with room for rounding.
    assert (F(1, 2)/F(98, 100))**2 < F(1, 2)
    # The two avoidance inequalities are incompatible.
    assert F(1, 2)-F(1, 100) > -F(1, 2)+F(1, 100)


if __name__ == "__main__":
    branch_test()
    path_test()
