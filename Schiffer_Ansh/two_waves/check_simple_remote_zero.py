"""Deterministic checks for the proof at a simple remote zero. Requires SymPy."""
from fractions import Fraction as Q

import sympy as s


def kernel():
    x, y, p = s.symbols('x y p')
    for n in range(2, 11):
        J = sum((-p*x*y)**j/s.factorial(j)**2 for j in range(n+1))
        assert s.diff(J, y).subs(x, 0) == 0
        assert s.expand(s.diff(J, x, y) + p*J - p*(-p*x*y)**n/s.factorial(n)**2) == 0
    print("Mixed equation and vanishing endpoint derivative through order ten")


def balances():
    count = [0, 0, 0]
    # At scale a, surviving terms v and v^m must have equal weight
    # after multiplying the first row by x^(H-h).
    for h in range(1, 8):
        for H in range(h, 25):
            for m in range(2, 8):
                for d in [Q(1, 4), Q(1), Q(3), Q(10), Q(H-m*h, m-1)]:
                    if d <= 0:
                        continue
                    a = max(h+d, (H+d)/m)
                    e1, e2 = a-h-d, m*a-H-d
                    assert min(e1, e2) == 0
                    if e1 == e2:
                        count[2] += 1
                        assert (m-1)*a == H-h
                    else:
                        count[0 if e1 == 0 else 1] += 1
                    if e1 == 0:
                        assert H-h+a == H+d
                    if e2 == 0:
                        assert m*a == H+d
                    assert H-1+(1+d) == H+d
    print("First, second, simultaneous balances", count)


def double_roots():
    # Test a normalized double root using x=s^(m-1) to clear powers.
    t, v = s.symbols('t v')
    cases = 0
    for m in range(2, 9):
        for gap in range(m, m+6):
            F = v**m - m*t**((m-1)*gap)*v + (m-1)*t**(m*gap)
            at = {t: 1, v: 1}
            assert F.subs(at) == s.diff(F, v).subs(at) == s.diff(F, t).subs(at) == 0
            assert s.diff(F, v, 2).subs(at) == m*(m-1)
            assert s.diff(F, t, 2).subs(at) == m*(m-1)*gap**2
            cases += 1
    print("Double roots nondegenerate in both variables", cases)


def implicit():
    c, b, g, z, u, us, l, a, x = s.symbols('c b g z u us l a x')
    for d in range(1, 7):
        # a is the scalar action of D_L u. l stands for M L.
        B = (z+x**d*((1+d)*u+x*us-a*l))/(1-x**(1+d)*a*g)
        dx = -l + x*B*g
        rhs = z + x**d*((1+d)*u+x*us+a*dx)
        assert s.cancel(B-rhs) == 0
        assert s.Matrix([[z, -c], [b, 0]]).det() == c*b
    print("Weighted state elimination and determinant passed")


if __name__ == '__main__':
    kernel()
    balances()
    double_roots()
    implicit()
