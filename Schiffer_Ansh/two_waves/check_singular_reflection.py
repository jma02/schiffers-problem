"""Exact and elementary checks for a reflection singular at an unjoined edge."""
from math import exp, sqrt, log
import sympy as sy


def cone_and_weight():
    # |s| <= |x|+y <= sqrt(2)|x+iy| when |s-x| <= y.
    for s in (.0001, .03, .2, .5, 1.0):
        for v in range(1, 31):
            y = v/30
            for j in range(-10, 11):
                x = s + y*j/10
                assert log(2+abs(1/(x+1j*y))**4) <= log(2+4/s**4)+1e-13
    # C sqrt(x) <= K x/2 + C^2/(2K). Bound the Volterra norm.
    for c in (1, 5, 25, 100, 1000):
        k = 16*c*c
        assert c*exp(c*c/(2*k))*2/k < 0.5


def integrate(poly, var, lo, hi):
    poly = sy.Poly(poly, var, domain="EX")
    return sy.expand(sum(a*(hi**(i+1)-lo**(i+1))/(i+1)
                         for (i,), a in poly.terms()))


def check_diagonal():
    # Compute modulo lambda^4. Set A(v)=v and take a nonlinear B.
    # omega=dv. The vertical history alone gives (13).
    x, v, s, z = sy.symbols("x v s z")
    order = 4
    b = lambda t: t + 7*t**4
    # Vertical trace from (13) at X=0. The integral in the
    # vertical rectangular formula can be taken along B(s).
    g = []
    for n in range(order):
        jn = (-1)**n/sy.factorial(n)**2
        g.append(-integrate(jn*((-s)*(b(v)-b(s)))**n, s, 0, v))
        lhs = -integrate(jn*((x-s)*(b(v)-b(s)))**n, s, 0, v)
        rhs = g[n]
        for l in range(1, n+1):
            k = (-1)**l*l*x**l*(b(v)-b(s))**(l-1)/sy.factorial(l)**2
            rhs += integrate(k*g[n-l].subs(v, s)*sy.diff(b(s), s), s, 0, v)
        assert sy.expand(lhs-rhs) == 0

    # Now B(v)=v, A(v)=b(v). With f(X)=X^3+X, build the
    # primitive solution. Check both the PDE and the zero diagonal.
    initial = x**3+x
    derivative = sy.diff(initial, x)
    prev = None
    for n in range(order+1):
        field = integrate(derivative.subs(x, z), z, b(v), x)
        assert sy.expand(field.subs(x, b(v))) == 0
        assert sy.expand(field.subs(v, 0) - (initial if n == 0 else 0)) == 0
        if n:
            assert sy.expand(sy.diff(field, x, v) + prev) == 0
        prev = field
        derivative = -integrate(field.subs(v, s), s, 0, v)


if __name__ == "__main__":
    cone_and_weight()
    check_diagonal()
    print("Cone, Volterra norm, vertical integral and moving primitive passed.")
