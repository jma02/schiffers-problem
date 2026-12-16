"""Polynomial checks for arbitrary-circular-limits-at-opposite-incidence.md.
Requires sympy. The proof treats every finite list of shifts.
"""
from sympy import symbols, expand, Poly, Rational, series

n, x, y = symbols("n x y")


def check(c, L):
    rows = {0: (1, 0), -1: (0, 1)}
    for j in range(L):
        rows[j+1] = tuple(expand(2*(n+j)/c*u-v)
                          for u, v in zip(rows[j], rows[j-1]))
        A, D = rows[j+1]
        for i in range(j+1):
            a, d = rows[i]
            det = Poly(a*D-d*A, n)
            assert det.degree() == j-i
            assert det.LC() == -(2/c)**(j-i)
        # Substitute the pole for this shift at one large n.
        # The determinant checks already certify formal distinctness.
        pole = -Poly(A, n).eval(1000)/Poly(D, n).eval(1000)
        for i in range(j+1):
            a, d = rows[i]
            assert Poly(a, n).eval(1000)+pole*Poly(d, n).eval(1000) != 0

    # Formal expansion of H_{n-1}/H_n through three terms.
    a = c/2
    b = a*x+a*x**2+(a+a**3)*x**3
    for j in range(1, min(L, 5)+1):
        A, D = rows[j]
        poly = expand((A+D*y).subs({n: 1/x, y: b})*x**j)
        assert poly.subs(x, 0) == 1/a**j
        normalized = series(1/poly**2, x, 0, 2).removeO()
        assert expand(normalized-a**(2*j)*(1-j*(j-1)*x)) == 0
    print("radius", c, "verified shifts", L)


if __name__ == "__main__":
    check(Rational(1), 8)
    check(Rational(53, 2), 10)
