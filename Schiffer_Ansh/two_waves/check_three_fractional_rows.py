"""Checks for three-rows-at-a-fractional-contact.md. Requires SymPy."""
from math import gcd
import sympy as sp


def identities():
    m, beta, r, B = sp.symbols("m beta r B")
    h = m*beta-r
    A, L2 = -beta/2, -(1+r)/2
    L3 = (h-1)*L2-(h-1)*(h-2)/6+m*B+m*(m-1)*A**2/2
    assert sp.expand(L3).coeff(m, 2) == -beta**2/24
    a, b, c = sp.symbols("a b c")
    for f in (m*(m-1)/2, L3):
        mat = sp.Matrix([[1, j, f.subs(m, j)] for j in (a, b, c)])
        factor = sp.cancel(mat.det()/((b-a)*(c-a)*(c-b)))
        assert factor == sp.expand(f).coeff(m, 2)
        print("Quadratic coefficient:", factor)


def powers():
    # All powers in units of 1/Q, R representing the exponent r.
    count = 0
    for Q in range(4, 35):
        for R in range(Q+1, 6*Q):
            if gcd(R, Q) != 1:
                continue
            pure = {0, R, 2*R, 3*R}
            shifted = {n*Q+j*R for n in range(1, 3*R//Q+1)
                       for j in range(4) if n*Q+j*R <= 3*R}
            assert not (pure & shifted)
            for n in range(R//Q+1, 3*R//Q+1):
                d = n*Q-R
                assert R+d in shifted
                if d < R:
                    assert R+d < R+2*d < 3*R
                    assert R+2*d not in pure | shifted
                else:
                    assert R+2*d > 3*R
                count += 1
    print("Shifted exponent trials:", count)


if __name__ == "__main__":
    identities()
    powers()
