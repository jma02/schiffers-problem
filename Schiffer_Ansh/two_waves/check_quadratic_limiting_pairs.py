"""Symbolic checks for quadratic-test-for-limiting-pairs.md (SymPy)."""
import sympy as S


def endpoint():
    # Conjugates z and zb are independent formal variables here.
    z, zb, w, w0, z0, p, mu, mc = S.symbols("z zb w w0 z0 p mu mc")
    dz, dzb, dw, dwb, s, t = S.symbols("dz dzb dw dwb s t")
    # Only monomials through m=1 contribute to first partials on an axis.
    J = sum((-p*s*t)**m/S.factorial(m)**2 for m in range(6))
    js, jt = S.diff(J, s), S.diff(J, t)
    assert js.subs(s, 0) == -p*t
    assert jt.subs(s, 0) == 0
    assert jt.subs(t, 0) == -p*s
    xx, yyc, P, Pc, A2, yy0 = S.symbols("xx yyc P Pc A2 yy0")
    # Differentiate P_x plus conjugate(P_y) at (z,zb).
    first = xx*dz - p*P*dzb + mu*dw*js.subs({s: 0, t: zb-w})
    second = yyc*dz - p*Pc*dzb + mc*dwb*jt.subs({s: 0, t: z-w0})
    got = (first+second).subs(Pc, -P)
    assert S.expand(got - (xx+yyc)*dz + p*(zb-w)*mu*dw) == 0
    dmu = (A2-yy0)*dw - mu*dw*jt.subs({s: z0-z, t: 0})
    assert S.expand(dmu - (A2-yy0 + p*(z0-z)*mu)*dw) == 0
    print("Equation (5) checked")


def fourth_degree():
    a, b, c, h, alpha, beta, gamma = S.symbols("a b c h alpha beta gamma")
    x = alpha*h**2+beta*h**3+gamma*h**4
    q = a*h**2+b*h*x+c*x**2
    # Symmetric polarization on X and X' from equation (6).
    polar = a*h+b*(h*S.diff(x, h)+x)/2+c*x*S.diff(x, h)
    assert S.expand(S.diff(q, h)-2*polar) == 0
    coeff = [S.expand(q).coeff(h, j) for j in range(2, 5)]
    assert coeff == [a, b*alpha, b*beta+c*alpha**2]
    assert S.Matrix(coeff).jacobian([a, b, c]).det() == alpha**3
    print("Projected fourth-degree calculation checked")


def resultant():
    a, b, c, d, e, f = S.symbols("a b c d e f")
    syl = S.Matrix([[a,b,c,0], [0,a,b,c], [d,e,f,0], [0,d,e,f]])
    r = (a*f-c*d)**2-(a*e-b*d)*(b*f-c*e)
    assert S.expand(syl.det()-r) == 0
    # The tangent plane has eta = xi, with xi = s + i t.
    s, t = S.symbols("s t", real=True)
    M = S.Matrix([[1,0,-1,0], [0,1,0,-1], [0,0,0,0], [0,0,0,0]])
    assert M.rank() == 2 and M*S.Matrix([s,t,s,t]) == S.zeros(4, 1)
    q1, q2 = S.expand((s+S.I*t)**2).as_real_imag()
    assert (q1, q2) == (s**2-t**2, 2*s*t)
    assert r.subs(dict(zip((a,b,c,d,e,f), (1,0,-1,0,2,0)))) == -4
    # Two independent quadratics with a common real linear factor.
    l, m, u, v, x, y = S.symbols("l m u v x y")
    shared = (l*u, l*v+m*u, m*v, l*x, l*y+m*x, m*y)
    assert S.expand(r.subs(dict(zip((a,b,c,d,e,f), shared)))) == 0
    print("Resultant checked, including the nonzero example and common factors")


if __name__ == "__main__":
    endpoint()
    fourth_degree()
    resultant()
