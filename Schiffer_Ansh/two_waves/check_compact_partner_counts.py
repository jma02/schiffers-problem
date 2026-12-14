"""Finite algebra checks for counts over compact sets. Requires SymPy."""
from fractions import Fraction as Q

import sympy as s


def scales():
    cases = 0
    for m in range(2, 8):
        for n in range(m+1, 10):
            for h in range(1, 6):
                for H in range(h, 16):
                    # (h+D)/m=(H+D)/n is the simultaneous balance.
                    for D in [Q(1, 5), Q(4), Q(60), Q(m*H-n*h, n-m)]:
                        if D <= 0:
                            continue
                        d = D-min(D/2, Q(1, 16), Q(h, 16*m))
                        a = max((h+D)/m, (H+D)/n)
                        trial = max((h+d)/m, (H+d)/n)
                        assert d + trial > D
                        assert min(m*a-h-D, n*a-H-D) == 0
                        for order, power in [(h, m), (H, n)]:
                            assert trial*(power+1) > order+D
                        cases += 1
    print("Remainder inequalities", cases)


def double_balance():
    x, v = s.symbols('x v')
    # g(v)=(n-m)-n*v^m+m*v^n, G(x,v)=x^(na)*g(v/x^a)
    # after clearing denominators in x by x=t^(n-m).
    for m in range(2, 7):
        for n in range(m+1, 9):
            for gap in range(1, 5):
                G = (n-m)*x**(n*gap)-n*x**((n-m)*gap)*v**m+m*v**n
                at = {x: 1, v: 1}
                assert G.subs(at) == s.diff(G, v).subs(at) == s.diff(G, x).subs(at) == 0
                assert s.diff(G, v, 2).subs(at) == m*n*(n-m)
                assert s.diff(G, x, 2).subs(at) == m*n*(n-m)*gap**2
    print("Double roots with both remote orders above one passed")


def mixed():
    # Solve D_{zv}=-p(D+A) with D(z,0)=0 and D(0,v)=v^m.
    z, v, p = s.symbols('z v p')
    for m in range(2, 7):
        for h in range(1, 5):
            A = z**h
            D = v**m
            for _ in range(4):
                D = v**m - p*s.integrate(s.integrate(D+A, (z, 0, z)), (v, 0, v))
            assert s.expand(D).coeff(v, 1) == -p*z**(h+1)/(h+1)
            assert s.expand(D.subs(z, 0)) == v**m and D.subs(v, 0) == 0
    print("Mixed displacement and the leading cancellation passed")


def weight():
    # Real part of the complex boundary integral on the unit half-disk.
    x = s.symbols('x', real=True)
    for n in range(1, 9):
        f = x**n*((2+s.I)*x**2+(3-s.I)*x**3+s.I*x**4)
        g = s.cancel(f/x**n)
        diameter = s.integrate(2*s.re(g)**2 - s.expand_complex(g*s.conjugate(g)), (x, -1, 1))
        primitive = s.integrate(g**2, x)
        arc = primitive.subs(x, -1)-primitive.subs(x, 1)
        assert s.simplify(diameter+s.re(arc)) == 0
    print("Weighted boundary identity passed")


if __name__ == "__main__":
    scales()
    double_balance()
    mixed()
    weight()
