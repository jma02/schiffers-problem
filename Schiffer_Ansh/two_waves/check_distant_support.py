"""Exact checks for the limiting polynomials in distant-supporting-points.md."""

import sympy as sp


y, z, s, t = sp.symbols("y z s t", real=True)
I = sp.I


def operator(P):
    return sp.diff(P, y, 2) + sp.diff(P, z, 2) + 2*I*sp.diff(P, z)


def homogeneous_solution(m):
    """Start with y**m and set every free lower-order constant to zero."""
    term = y**m
    total = term
    for _ in range(m):
        term = sp.integrate(I*(sp.diff(term, y, 2) + sp.diff(term, z, 2))/2, z)
        total += term
    return total


def check(m):
    P = homogeneous_solution(m)
    assert sp.expand(operator(P)) == 0
    Q = sp.Poly(P, y, z)
    assert max(a+2*b for a, b in Q.monoms()) == m
    H = sum(coef*s**a for (a, b), coef in Q.terms() if a+2*b == m)
    # Substitute s = exp(-i pi/4) t and divide by exp(-i pi m/4).
    phase = (1-I)/sp.sqrt(2)
    assert sp.simplify(sp.expand(H.subs(s, phase*t)/phase**m)
                       - sp.hermite_prob(m, t)) == 0
    assert sp.gcd(sp.Poly(H, s), sp.Poly(sp.conjugate(H), s)).monic().as_expr() == s**(m % 2)
    # These polynomials are even/odd in y. At odd m the real zero
    # line must be present and cannot be a repeated common factor.
    assert sp.gcd(Q, sp.Poly(sp.conjugate(P), y, z)).monic().as_expr() == y**(m % 2)


if __name__ == "__main__":
    for degree in range(1, 19):
        check(degree)
    print("PDE, leading weights, Hermite rotation and common factors passed in degrees 1 through 18.")
