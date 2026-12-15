"""Coefficient checks for dependent-quadratics-at-limiting-pairs.md."""
import sympy as S


def reduced_equations():
    # The two rows use independent copies of this scalar computation.
    h, x2, x3, x4 = S.symbols("h x2 x3 x4")
    A, B, C, e = S.symbols("A B C e")
    y = x2*h**2 + x3*h**3 + x4*h**4
    q = A*h**2 + 2*B*h*y + C*y**2
    derivative = (A*h + B*y) + (B*h + C*y)*y.diff(h) + e*y.diff(h)
    assert S.expand((q/2+e*y).diff(h)-derivative) == 0
    coeff = [S.expand(q).coeff(h, j) for j in range(2, 5)]
    assert S.Matrix(coeff).jacobian([A, B, C]).det() == 2*x2**3
    # A common root (1,m) gives the mixed term B+m*C after the shear.
    m, s, t = S.symbols("m s t")
    shifted = S.expand((A*s**2 + 2*B*s*t + C*t**2).subs(t, m*s+t))
    assert shifted.coeff(s, 1).coeff(t, 1) == 2*(B + m*C)
    print("Fourth-order limit and mixed term verified")


def singular_equation():
    # Rank-one projection from an arbitrary row and column, evaluated
    # in dimension four. The proof uses only the two projection identities.
    v = S.Matrix(S.symbols("v0:4"))
    row = S.Matrix(1, 4, S.symbols("a0:4"))
    lam = (row*v)[0]
    P = v*row/lam
    I = S.eye(4)
    assert (P*P-P).applyfunc(S.cancel) == S.zeros(4)
    # For N=-I-P, t*d/dt-N has these inverse multipliers on t^n.
    n = S.symbols("n", integer=True, nonnegative=True)
    inverse = (I-P)/(n+1) + P/(n+2)
    assert (((n+1)*I+P)*inverse-I).applyfunc(S.cancel) == S.zeros(4)
    print("Projection and the two integral multipliers verified")


def strictly_stronger():
    # Coefficients in the basis s^2, st, t^2.
    Q = S.Matrix([[0, 1, 0], [0, 0, 1]])
    assert Q.rank() == 2
    a, b, c, d, e, f = list(Q)
    assert (a*f-c*d)**2 - (a*e-b*d)*(b*f-c*e) == 0
    assert (b*f-c*e) == 1
    print("Common root with independent forms verified")


if __name__ == "__main__":
    reduced_equations()
    singular_equation()
    strictly_stronger()
