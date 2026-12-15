"""Verify the third shift in fractional-denominator-at-most-five.md. SymPy."""
from fractions import Fraction as F
from math import factorial, gcd
import sympy as s


def target(H, beta, e, p, A, B2):
    J = H*(H+beta+2)
    return (-e**2*(beta-2)*A/2 - e*(beta+2)*B2
            - p*e*beta*(beta-1)/(2*(beta+1))
            + e*beta*(e**2/12+p/2)*((beta+1)/(J+beta+1)+2*(beta-2)/(J+2*beta)))


def symbolic():
    H, beta, e, p, A, B2 = s.symbols("H beta e p A B2")
    ell = -1-e**2/(2*p)
    B = -e*(beta-1)/(2*(beta+1))
    a, c = 1/(H+1), beta/(H+beta)
    g = e*a
    a1, c1 = (g+2*A)/(H+2), (beta*g+(beta+1)*B)/(H+beta+1)
    a20, c20 = a/(H+2), (c+beta*a)/(H+beta+1)
    q, L = e*a1-e**2*a20/2, p*(c-a)
    c2 = (L+beta*q+(beta+1)*B*g+(beta+2)*B2)/(H+beta+2)
    c21 = (c1+beta*a1+2*A*c+(beta+1)*B*a)/(H+beta+2)
    c30 = (c20+beta*a20)/(H+beta+2)
    rhs = (p*(c1+A*c-a1-B*a)-e*c2+e**2*c21/2-e**3*c30/6
           + p*ell*(c*A-2*A/(H+2)))
    assert s.cancel(s.together(rhs*(H+beta+2)-target(H, beta, e, p, A, B2))) == 0
    print("Symbolic reduction to the strictly convex function checked")


def direct(P, Q, multiple):
    # Ordinary polynomials in x and u, keeping the coefficient linear in u.
    # In primitives divide by x^H on both sides. Use no closed formulas for
    # the second and third primitives or the boundary source at shift three.
    beta, m = F(P, Q), Q*multiple
    H, r = beta*m, beta-1
    p, e = F(3, 7), F((-1)**multiple*(Q+2), 9)
    ell = -1-e**2/(2*p)
    A, B, B2 = F(Q, P+2), -e*r/(2*(beta+1)), F(7, -P)
    x, u, v = s.symbols("x u v")
    Z = x*(1+u)+x**2*(A+B*u)+B2*x**3*u
    dz = s.expand(s.diff(Z, x)+r*u*s.diff(Z, u)/x)

    def coeff(poly, j, l):
        return s.expand(poly).coeff(x, j).coeff(u, l)

    def primitive(poly):
        return sum(x**(j+1)*u**l*term/(H+j+1+l*r)
                   for (j, l), term in s.Poly(poly*dz, x, u).terms()
                   if j < 3 and l < 2)

    def transport(poly):
        result = poly
        for n in range(1, 4):
            poly = primitive(poly)
            result += (-e)**n*poly/factorial(n)
        return result

    G = s.S.One
    # Enforce zero ordinary terms at shifts one and two on the remote graph.
    for i in (1, 2):
        G -= coeff(transport(G), i, 0)*x**i
    # The conjugate fractional variable v contributes with opposite sign
    # upon taking the imaginary part of a real-coefficient expression.
    physical = p*Z.subs(u, v)*primitive(G)
    for i in (2, 3):
        lval = coeff(physical.subs(v, 0), i, 1) - coeff(physical.subs(u, 0), i, 0).coeff(v, 1)
        G += x**i*u*lval
    remote = transport(G)
    # -pt I_0 A and -pz I_v f, where f/x^H starts with -1.
    result = remote - p*ell*x*u*primitive(remote) + p*ell*Z*x*u/(m+1)
    assert coeff(result, 3, 1)*(H+beta+2) == target(H, beta, e, p, A, B2)


if __name__ == "__main__":
    symbolic()
    count = 0
    for Q in range(6, 11):
        P = 2*Q+1
        for multiple in (1, 2, 4):
            direct(P, Q, multiple)
            count += 1
        for R in range(Q+1, 6*Q):
            if gcd(R, Q) != 1:
                continue
            assert 5*R+Q < Q*R
            for j in range(4):
                for l in range(6):
                    power = j*Q+l*R
                    assert [i for i in range(power//R+1) if (power-i*R) % Q == 0] == [l]
    print(count, "independent rational coefficient calculations passed")
