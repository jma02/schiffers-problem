"""Symbolic checks for two-waves-at-arbitrary-simple-pole-slopes.md.
Requires SymPy. The checks are separate from the proof of finite dimension.
"""
import sympy as s


def check_recurrence():
    # E_j = g^(j-1)*D_j, u replaces g*z.
    n, u = s.symbols("nu u")
    last = s.Poly(1, n, u)
    current = s.Poly(n + 2, n, u)
    assert current.degree(u) == 0
    for j in range(3, 41):
        last, current = current, (n+j)*current - u*last
        assert current.degree(n) == j-1
        assert current.nth(j-1, 0) == 1
        assert current.nth(j-3, 1) == -(j-2)
        assert all(a <= j-3 for (a, b), _ in current.terms() if b > 0)
        assert all(a < j-3 for (a, b), _ in current.terms() if b > 1)
    print("Endpoint polynomials through degree 39 passed")


def check_separation():
    x, t = s.symbols("x t", positive=True)
    nu, g, d = s.symbols("nu g gamma2")
    z, y = s.symbols("z y")
    L, A = map(s.Function, ("L", "A"))
    field = t**(nu+1) * L(x/t) * A(x*t)
    residual = (field.diff(x, t) - (g/t**2 + d)*field)/t**(nu-1)
    expected = ((nu*L(z).diff(z) - z*L(z).diff(z, 2) - g*L(z))*A(y)
                + t*t*L(z)*(y*A(y).diff(y, 2) + (nu+2)*A(y).diff(y) - d*A(y)))
    assert s.simplify(residual - expected.subs({z:x/t, y:x*t})) == 0
    print("Exact mixed derivative and separation passed")


def check_cubic():
    z = s.symbols("z")
    r, delta, eps = s.symbols("r delta eps", positive=True)
    c = (r + 1/r)/2
    p = (z+r)*(z+1/r)*(z+c)
    ell = (z+r)**2*(z+1/r)**2
    q = p-p.subs(z, -1)*ell/ell.subs(z, -1)
    G = z + delta*p + s.I*eps*q
    assert s.simplify(q.subs(z, -1)) == 0
    for a in (-r, -1/r):
        assert s.simplify(G.subs(z, a)-a) == 0
        assert s.simplify(G.diff(z).subs(z, a)
                          - 1 - (delta+s.I*eps)*(1/r-r)**2/2) == 0
    ratio = G.diff(z).subs(z, -1/r)/s.conjugate(G.diff(z).subs(z, -r))
    assert s.simplify(ratio*s.conjugate(ratio)-1) == 0
    print("Two fixed points and the unit-modulus relative slope passed")


if __name__ == "__main__":
    check_recurrence()
    check_separation()
    check_cubic()
