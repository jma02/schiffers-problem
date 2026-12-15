"""Check the projected equations and the fractional exponents. Requires SymPy."""
from fractions import Fraction
from math import gcd
import sympy as sp


def series():
    y, beta, r, m, j, L2, L3, A, B = sp.symbols('y beta r m j L2 L3 A B')
    Y = 1-y-L2*y**2-L3*y**3
    U = 1+A*y+B*y**2

    def power(base, exponent, order):
        return sum(sp.binomial(exponent, n)*(base-1)**n for n in range(order+1))

    def term(expr, n):
        return sp.factor(sp.expand_func(expr).expand().coeff(y, n))

    h = beta*m-r
    first = power(Y, h, 3)-1+h*y*power(U, m, 2)
    other = power(Y, beta*j, 2)-2*power(U, j, 2)+1
    assert term(first, 1) == 0
    quadratic = term(first, 2)
    solution = sp.solve([quadratic, quadratic.subs(m, 1)], [A, L2], dict=True)[0]
    assert sp.simplify(solution[A]+beta/2) == 0
    assert sp.simplify(solution[L2]+(r+1)/2) == 0
    assert sp.simplify(term(other, 1).subs(solution)) == 0
    root = sp.solve(term(other, 2).subs(solution), B)[0]
    assert sp.simplify(root-beta*(beta*j+beta+2*r)/8) == 0
    third = sp.solve(term(first, 3).subs(solution).subs(B, root), L3)[0]
    difference = sp.factor(third-third.subs(m, 1))
    assert sp.simplify(difference-beta*(m-1)*(beta*(3*j-m-1)+2*r)/24) == 0
    print("Second coefficient of U:", sp.factor(root))
    print("Difference at degree three:", difference)


def shifts():
    tested = 0
    for Q in range(3, 23):
        for P in range(2*Q+1, 6*Q):
            if gcd(P, Q) != 1:
                continue
            beta = Fraction(P, Q)
            for h in range(1, 5):
                r = beta-h
                if r <= 1:
                    continue
                degree = 2 if Q == 3 else 3
                pure = [n*r for n in range(degree+1)]
                for n, p in enumerate(pure):
                    assert all((p-q).denominator != 1 for q in pure[:n])
                for offset in range(1, int(r)+1):
                    d = r-offset
                    assert d > 0 and (r+d).denominator != 1
                    assert (r+d-r).denominator != 1
                assert 0 < 2*r/beta < 2 and 2*r/beta != 1
                tested += 1
    print("Exponent and shift checks:", tested)


if __name__ == "__main__":
    series()
    shifts()
