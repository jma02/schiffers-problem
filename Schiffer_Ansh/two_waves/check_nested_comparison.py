"""Exact polynomial checks for finite-data-for-nested-matches.md. Run with SymPy."""
import sympy as sp

z, y = sp.symbols("z y", real=True)
Q, col = sp.Rational, sp.Matrix
p = Q(7, 5)
yb = Q(-1, 4)


def primitive(f, a, b):
    """Integrate polynomials in y, component by component."""
    def one(v):
        g = sp.Poly(v, y).integrate().as_expr()
        return g.subs(y, b) - g.subs(y, a)
    return f.applyfunc(one)


def zero(m):
    assert all(sp.expand(v) == 0 for v in m), m


def test_moving_endpoints():
    # Arbitrary solution jet at z=0 with nonconstant y-trace.
    m0 = col([1 + 3*y - 2*y**3, 4 + y**2 + y**4])
    m1 = col([2, -5]) - p * primitive(m0, yb, y)
    m2 = col([-2, 1]) - p * primitive(m1, yb, y)
    M = m0 + z*m1 + z**2*m2/2
    D = M.diff(y)
    zero((D.diff(z) + p*M).subs(z, 0))
    zero((D.diff(z, 2) + p*M.diff(z)).subs(z, 0))
    L = col([[1 + z**2 + z, 2 - z + 3*z**2]])
    assert L.col_join(L.diff(z)).subs(z, 0).det() != 0
    a, b = 1 - z + z**2, -2 + 4*z + 2*z**2
    delta = b - a

    def K(v):
        endpoints = b.diff(z)*v.subs(y, b) - a.diff(z)*v.subs(y, a)
        return (L.diff(z) * primitive(v, a, b) + L * endpoints
                - p * L * primitive(primitive(v, a, y), a, b))

    g0, g1 = L*M.subs(y, a), L*M.subs(y, b)
    rhs = g1.diff(z) - g0.diff(z) + p*delta*g0
    zero((rhs - K(D)).subs(z, 0))
    # K' differentiates the operator with its input held fixed.
    T = M.subs({z: 0, y: yb})
    d0 = D.subs(z, 0)
    Kprime = K(d0).diff(z)
    zero((rhs.diff(z) - Kprime + p*K(T + primitive(d0, yb, y))).subs(z, 0))
    zero(K(T) - delta*L.diff(z)*T - (delta.diff(z) - p*delta**2/2)*L*T)
    print("Moving endpoints, frozen operator derivative and constant term passed.")


def test_diagonal():
    # Independent rectangle recursion with anchor (0,0), compared to (7).
    n = 9
    h = [sp.Integer(3)] + [i + (i**2-1)*sp.I for i in range(1, n+1)]

    def rectangle(horizontal, vertical):
        c = {(i, 0): v for i, v in enumerate(horizontal)}
        c.update({(0, j): v for j, v in enumerate(vertical)})
        for i in range(1, n+1):
            for j in range(1, n+1):
                c[i, j] = -p*c[i-1, j-1]/(i*j)
        return c

    M = rectangle(h, [h[0]] + [0]*n)
    full = rectangle(h, [sp.conjugate(v) for v in h])
    for (i, j), v in full.items():
        corner = h[0]*(-p)**i/sp.factorial(i)**2 if i == j else 0
        assert sp.expand(M[i, j] + sp.conjugate(M[j, i]) - corner - v) == 0
    print("All 100 coefficients of the reflected rectangle identity passed.")


if __name__ == "__main__":
    test_moving_endpoints()
    test_diagonal()
