"""Checks for fractional-linear-ratios-of-two-patterns.md. Requires SymPy."""
import sympy as s

I = s.I
x, y, c = s.symbols('x y c', real=True)
P, Q, Pc, Qc = s.symbols('P Q Pc Qc')
values = (P, Q, Pc, Qc)
dy = (c*P-Q, P-c*Q, c*Pc-Qc, Pc-c*Qc)
def derivative(f):
    return s.expand(s.diff(f, y) +
                    sum(s.diff(f, u)*du for u, du in zip(values, dy)))

S = P*Pc+Q*Qc
R = P*Qc
assert derivative(S) == s.expand(2*c*derivative(R))
assert derivative(R) == P*Pc-Q*Qc
assert derivative(derivative(P)) == s.expand((c*c-1)*P)
assert s.expand(s.diff((x-I*y)*R, x)-I*derivative((x-I*y)*R)
                + I*(x-I*y)*derivative(R)) == 0

X = s.Matrix([x, y])
J = s.Matrix([[0, -1], [1, 0]])
g = s.Function("g")(x, y)   # denotes the conjugated second entry
f = s.Function("f")(x, y)
def grad(u):
    return s.Matrix([s.diff(u, k) for k in X])
def div(v):
    return sum(s.diff(u, k) for u, k in zip(v, X))
T = grad(f)*grad(g).T + grad(g)*grad(f).T + s.eye(2)*(f*g-grad(f).dot(grad(g)))
for Z, expected in [(X, 2*f*g), (J*X, 0), (X+I*J*X, 2*f*g)]:
    expr = div(T*Z)-expected
    for u in (f, g):
        expr = expr.subs(s.diff(u, y, 2), -u-s.diff(u, x, 2))
    assert s.expand(expr) == 0

# Rational parametrization checks all unit normals except one limit.
t = s.symbols("t", real=True)
nu = s.Matrix([(1-t*t)/(1+t*t), 2*t/(1+t*t)])
n = nu[0]+I*nu[1]
nc = nu[0]-I*nu[1]
Un, Vn = I*nc*P, I*n*Q
assert s.cancel((-I*nu[0]+nu[1])*Un-P) == 0
assert s.cancel((-I*nu[0]-nu[1])*Vn-Q) == 0
assert s.cancel(Un*(-I*nc*Qc)*(X+I*J*X).dot(nu)
                -(x-I*y)*R*(nu[0]-I*nu[1])) == 0
# 2M = 4M + 2 c Integral(y R'), 2Re(U,V) = -Integral(y R').
M, Y, B = s.symbols("M Y B")
assert s.solve([2*M-4*M-2*c*Y, 2*B+Y], (M,Y)) == {M:2*B*c, Y:-2*B}
print("Scalar system, mixed stress, both normal factors and energy identity passed.")

# For r=2 the degree-one case in (11) already rules out both
# evaluations being zero. Test the real-linear evaluation constraints,
# including the opposite case where one value is conjugated.
for opposite in [False, True]:
    a, b = 1, -1 if opposite else I
    for p, q in [(1,0), (0,I), (I,1), (1,2)]:
        cols = []
        for j in range(2):
            for factor in (1, I):
                u, v = factor*p*a**j, factor*q*b**j
                terms = [u+s.conjugate(v)] if opposite else [u,v]
                cols.append([part(z) for z in terms for part in (s.re,s.im)])
        assert s.Matrix(cols).rank() == 2*(1 if opposite else bool(p)+bool(q))
for m in range(1, 101):
    for r in range(2, 2*m+3):
        upper = 2*max(0, 2*m-r+1)
        if r == 2:
            upper = 0 if m == 1 else upper-2
        assert 4*(2*m+1)-upper >= 4*m+8
print("Mixed real dimensions through order 100 passed.")
