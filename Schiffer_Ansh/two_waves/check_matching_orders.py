"""Checks of the algebra in matching-orders-at-a-wall.md. Requires SymPy."""
import sympy as S


def moving_base():
    u, v, v0, a1, a2, d1, d2, n1, n2, e = S.symbols(
        "u v v0 a1 a2 d1 d2 n1 n2 e")
    for tied in (0, 1):
        def equation(a, d, n):
            beta = -a - d*v0
            return u**n * (beta*u**e + d*v) + a
        eq = S.Matrix([equation(a1, d1, n1), equation(tied*a2, d2, n2)])
        at = {u: 1, v: v0}
        assert eq.subs(at) == S.zeros(2, 1)
        jacobian = eq.jacobian([u, v]).subs(at)
        expected = tied*(n2+e)*a2*d1 - (n1+e)*a1*d2
        assert S.expand(jacobian.det()-expected) == 0
    c, lam, m = S.symbols("c lam m", nonzero=True)
    g = c*((lam+v)**m-lam**m)
    assert g.subs(v, 0) == 0
    assert S.simplify(S.diff(g, v).subs(v, 0)-c*m*lam**(m-1)) == 0
    print("Both moving-base Jacobians checked")


def remote_base():
    a1, a2, h1, h2, c1, c2, lam, m1, m2, v, u = S.symbols(
        "a1 a2 h1 h2 c1 c2 lam m1 m2 v u", nonzero=True)
    D1, D2 = c1*lam**m1/(h1*a1), c2*lam**m2/(h2*a2)
    d1, d2 = m1*c1*lam**(m1-1), m2*c2*lam**(m2-1)
    for tied in (0, 1):
        P0 = tied*D1-D2
        eq = S.Matrix([h1*a1*u-c1*v**m1, h2*a2*(tied*u-P0)-c2*v**m2])
        at = {u: D1, v: lam}
        assert S.simplify(eq.subs(at)) == S.zeros(2, 1)
        det = eq.jacobian([u, v]).subs(at).det()
        assert S.simplify(det-(-h1*a1*d2+tied*h2*a2*d1)) == 0
    print("Both remote-base Jacobians checked")


def example():
    u, v = S.symbols("u v")
    # N = 1, physical orders 1,2 and remote orders 3,5.
    # Leading equations before comparing the auxiliary roots.
    raw = S.Matrix([u-1, u**2-1])
    assert raw.jacobian([u, v]).subs({u: 1, v: 1}).rank() == 1
    # In the proof row 1 has the larger gap, so swap these two rows.
    # Use a_i = c_i = lambda = 1. Gaps 3,2 give D1 = 1/2, D2 = 1.
    new = S.Matrix([2*u-v**5, 1-v**3])
    at = {u: S.Rational(1, 2), v: 1}
    assert new.subs(at) == S.zeros(2, 1)
    assert new.jacobian([u, v]).subs(at).det() == -6
    print("Example with unequal gaps: rank 1 becomes rank 2")


if __name__ == "__main__":
    moving_base()
    remote_base()
    example()
