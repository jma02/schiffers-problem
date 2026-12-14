"""Exact checks for the wall tangency argument. Requires SymPy."""
import sympy as s


def primitives():
    # Put the remote point at w=0. The jth primitive of w^m is
    # m! w^(m+j)/(m+j)!. Truncate the exponential after z^6.
    z, w, p = s.symbols('z w p')
    for m in range(1, 9):
        Y = sum((-p*z)**j * s.factorial(m)*w**(m+j)
                / (s.factorial(j)*s.factorial(m+j)) for j in range(7))
        assert s.expand(Y).coeff(w, m) == 1
        assert s.expand(Y).subs(w, 0) == 0
        defect = s.Poly(s.diff(Y, z, w) + p*Y, z)
        assert [degree for (degree,), c in defect.terms() if c] == [6]
    print("Frozen primitive and mixed equation through degree 5 passed")


def scaling():
    u, v, x, c1, c2, b1, b2 = s.symbols('u v x c1 c2 b1 b2')
    count = 0
    for h in range(1, 9):
        for m in range(max(2, h), 11):
            eq1 = c1*(u-1)-b1*v
            eq2 = c2*(u**h-1)/h - x**(m-h)*b2*v**m
            jac = s.Matrix([eq1, eq2]).jacobian([u, v])
            jac0 = jac.subs({u: 1, v: 0, x: 0})
            assert jac0 == s.Matrix([[c1, -b1], [c2, 0]])
            assert jac0.det() == b1*c2
            count += 1
    # A linear second remote term would invalidate this determinant.
    bad = s.Matrix([[c1, -b1], [c2, -b2]]).det()
    assert bad == b1*c2 - b2*c1
    print("Scaled Jacobians and the excluded linear case", count)


def state():
    u, x, ux, l1, l2, g1, g2, m = s.symbols('u x ux l1 l2 g1 g2 m')
    a, b = s.symbols('a b')
    B = (u+x*ux-a*l1-b*m*l2)/(1-x*(a*g1+b*g2))
    dx1 = -l1+x*B*g1
    dx2 = -m*l2+x*B*g2
    assert s.cancel(u+x*ux+a*dx1+b*dx2-B) == 0
    print("Elimination in the remainder equation passed")


if __name__ == "__main__":
    primitives()
    scaling()
    state()
