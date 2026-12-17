"""Exact checks for the two-axis cubic obstruction. Run with SymPy."""
import sympy as s

r, T, g, a, x, y, u, v = s.symbols("r T g a x y u v")
X = -T + x*T**2 + u*T**3
Y = y*T**2 + v*T**3


def matrix(f):
    return s.Matrix([s.expand(f).coeff(r, j) for j in (1, 2, 3)])


def coefficients(L, h, Z):
    # I and J by direct integration of the translated column. Differentiate
    # the primitive after substitution of the moving endpoint.
    I = -sum(r**j * Z**(j+1) / s.factorial(j+1) for j in range(4))
    J = -sum(r**j * Z**(j+2) / s.factorial(j+2) for j in range(4))
    op = lambda F: T*F.diff(T) + r*F
    primitive = J - sum(Z.coeff(T, n)*T**n *
                        sum((-r)**j/s.Integer(n)**(j+1) for j in range(4))
                        for n in (1, 2, 3))
    check = s.Poly(op(primitive) - I*(1 + T*Z.diff(T)), T, r)
    assert all(n >= 4 or m >= 4 for (n, m), c in check.terms() if c)
    f = (h - L*sum((-L*r)**j for j in range(4)))*I + primitive
    return {n: matrix(s.expand(f).coeff(T, n)) for n in (1, 2, 3)}


b_ratio, a_minus = s.symbols("rho a_minus", nonzero=True)
right = coefficients(1, a, X)
left = coefficients(g, a_minus, Y)
assert right[1].is_zero_matrix and left[1].is_zero_matrix
det2 = (g-1)*(2*g-1)*(7*g**2+3*g+1)/16
det3 = 2*(g-1)*(3*g-1)*(13*g**2+4*g+1)/81
Q = 7*g**2+3*g+1
for n, first, second, minor in ((2, x, y, det2), (3, u, v, det3)):
    system = right[n] - b_ratio*left[n]
    M = system.jacobian([first, second])*s.diag(1, 1/b_ratio)
    assert s.factor(M[1:, :].det() - minor) == 0
    forcing = system.subs({first: 0, second: 0})
    assert not forcing.has(b_ratio, a_minus)
    if n == 2:
        obstruction = s.factor(M.row_join(forcing).det())
        assert s.factor(obstruction+(g-1)*(2*g-1)*(a*Q-g**2)/32) == 0
        a2 = s.solve(obstruction, a)[0]
        x2, y2 = (M[1:, :].inv()*(-forcing[1:, :])).applyfunc(s.factor)
        assert s.factor(x2-(8*g**3-4*g**2-2*g-1)/(2*(g-1)*Q)) == 0
        assert all(s.factor(c) == 0 for c in system.subs(
            {x: x2, y: y2/b_ratio, a: a2}))
    else:
        determinant = s.factor(M.row_join(forcing.subs({x: x2, a: a2})).det())
        polynomial = s.Poly(277*g**5+9*g**4-127*g**3-101*g**2-32*g-5, g)
        assert s.factor(determinant - g**2*(3*g-1)*polynomial.as_expr() /
                        (243*Q**2)) == 0
        assert sum(abs(c) for c in polynomial.all_coeffs()[1:]) == 274 < 277
        print("cubic determinant:", determinant)
print("Both primitive identities, minors, quadratic and cubic tests passed.")
