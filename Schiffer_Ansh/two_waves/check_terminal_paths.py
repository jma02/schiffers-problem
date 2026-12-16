"""Algebra checks for separation-of-terminal-paths.md. Requires SymPy."""
import sympy as sp

I = sp.I


def scalar_form(b, h):
    def block(c):
        x, y = sp.re(c), sp.im(c)
        return sp.Matrix([[x, -y], [-y, -x]])
    return sp.diag(block(b), block(h))


def rank_checks():
    # Real coordinates on the graph eta=a*xi+b*conj(xi).
    for a, b, c, e in [(1, 0, -1, 1), (2, 1, -3*I, I),
                        (3, 2, -5*I, I), (1, 2, 3*I, I)]:
        K = sp.Matrix([[1, 0], [0, 1], [a+b, 0], [0, a-b]])
        m = sp.Matrix([[-a-b, 0, 1, 0], [0, b-a, 0, 1]])
        assert m*K == sp.zeros(2)
        b0, b1 = scalar_form(c, e), scalar_form(1, 0)
        assert K.T*b0*K == sp.zeros(2)
        assert (K.T*b1*K).det() == -1
        assert (K.T*b0).col_join(K.T*b1).rank() == 4
        assert (K.T*b0).rank() == 2
        assert (K.T*b0).col_join(m).rank() == 2
        D = I*(a-b)-I*(a+b)
        assert D == -2*I*b
        # A bracket displacement with zero first coordinate.
        value = D*(1+3*I)
        v = sp.Matrix([0, 0, sp.re(value), sp.im(value)])
        assert (K.T*b0*v == sp.zeros(2, 1)) == (b == 0)
    # A common null direction of two quadratics need not lie in both kernels.
    A, B = sp.Matrix([[0, 1], [1, 0]]), sp.diag(0, 1)
    u = sp.Matrix([1, 0])
    assert (u.T*A*u)[0] == (u.T*B*u)[0] == 0
    assert A.col_join(B).rank() == 2


def bracket():
    x, y, z, w, p, m, h, w1, w2, z1, z2 = sp.symbols(
        "x y z w p m h w1 w2 z1 z2")
    J = sum((-p*(x-z)*(y-w))**n/sp.factorial(n)**2 for n in range(6))

    def change(zp, wp):
        return (h*wp*J + m*(sp.diff(J, z)*zp + sp.diff(J, w)*wp))

    d = z1*w2-z2*w1
    extra = change(z1, w1)*w2-change(z2, w2)*w1
    assert sp.expand(extra + m*sp.diff(J, x)*d) == 0
    assert sp.expand(extra.subs(x, z) - m*p*(y-w)*d) == 0


def orders():
    # An excursion of size u^2 in w and u in z, with tiny displacement.
    u, t = sp.symbols("u t", positive=True)
    w = u**2*t*(1-t) + u**6*t
    z = u*t
    integral = lambda a: sp.integrate(a*sp.diff(w, t), (t, 0, 1))
    assert sp.simplify(integral(w)-w.subs(t, 1)**2/2) == 0
    assert sp.limit(integral(z)/u**3, u, 0) == -sp.Rational(1, 6)
    assert sp.limit(integral(w*z)/u**5, u, 0) == -sp.Rational(1, 60)
    for j in [1, 2]:
        exponent = 1/(j+sp.Rational(1, 2))
        assert exponent == (sp.Rational(2, 3) if j == 1 else sp.Rational(2, 5))
        assert j-sp.Rational(1, 2) > 0


if __name__ == "__main__":
    for check in (rank_checks, bracket, orders):
        check()
        print(check.__name__, "ok")
