"""Exact algebra and finite models for affine-line-compactness.md.

Run with Python 3 and SymPy. No boundary convergence claim depends on a test.
"""
import sympy as sp

s, r, t, z = sp.symbols("s r t z", real=True)
I = sp.I


def zero(expr):
    assert sp.simplify(expr) == 0, expr


def line():
    # Gram entries [p,p]=0, [p,W]=1+2i, [W,W]=10.
    alpha, beta = -1 - 2*I, 2 - I
    c = 1 / (alpha + beta / t)
    zero(c*(1+2*I) + sp.conjugate(c)*(1-2*I) + 10*c*sp.conjugate(c))
    assert sp.im(alpha/beta) != 0
    p, w = sp.symbols("p w")
    zero((1+t*alpha/beta)*(p+c*w) - p - t*(w+alpha*p)/beta)


def normal_orders():
    for m in range(1, 10):
        p = sp.im(sp.expand((s+I*r)**m))
        zero(sp.diff(p, s, 2)+sp.diff(p, r, 2))
        zero(sp.diff(p, s)**2+sp.diff(p, r)**2-m*m*(s*s+r*r)**(m-1))
        zero(sp.diff(p, r).subs(r, 0)-m*s**(m-1))
    # p=rP and the normal coefficient b of the Laplacian.
    b, a, a1 = sp.symbols("b a a1")
    p = r*(a+r*a1)
    zero((sp.diff(p, r, 2)+b*sp.diff(p, r)).subs(r, 0) - (2*a1+b*a))


def separated():
    a = sp.Function("a")(r)
    b = sp.Function("b")(s)
    L = b/a
    A2 = a*b
    zero(sp.diff(A2*L, r))
    zero(sp.diff(A2/L, s))
    zero(L*a-b)
    c, e = sp.symbols("c e")
    M = sp.Function("M")(s)
    m = M+c*r+e*r**2/2
    lap = sp.diff(sp.log(m), s, 2)+sp.diff(sp.log(m), r, 2)
    zero(M**2*lap.subs(r, 0)-M*(sp.diff(M, s, 2)+e)+sp.diff(M, s)**2+c**2)
    # F(w)=cosh(w) has |F'|^2 = sinh(X)^2 + sin(Y)^2.
    m = sp.sinh(r)**2+sp.sin(s)**2
    zero(sp.trigsimp(m*(sp.diff(m, r, 2)+sp.diff(m, s, 2))
                     - sp.diff(m, r)**2-sp.diff(m, s)**2, method="fu").expand(trig=True))


def kernels():
    # The second difference of the logarithm coefficients gains two powers.
    n = sp.symbols("n", positive=True, integer=True)
    zero(-1/(4*n)+1/(8*(n-1))+1/(8*(n+1))-1/(4*n*(n**2-1)))
    x, y = sp.symbols("x y", real=True)
    phi = -sp.log((s-t)**2+(x-y)**2)/(4*sp.pi)
    zero(2*sp.diff(phi, x, y).subs({x: 0, y: 0})-1/(sp.pi*(s-t)**2))
    # Phase a(s)=1+i*s. One point of positive mass at t.
    T = -sp.im((1+I*t)/(1+I*s))/(sp.pi*(s-t)**2)
    zero(sp.limit((s-t)*T, s, t)-1/(sp.pi*(1+t**2)))
    zero(sp.limit((s-t)**2*sp.diff(T, s), s, t)+1/(sp.pi*(1+t**2)))
    # A finite positive measure in an interval with a central gap.
    for n in (8, 27, 101):
        left = [sp.Rational(-j, n*n) for j in range(1, n+1)]
        for x in (sp.Rational(-1, 2*n*n), 0, sp.Rational(1, 2*n*n)):
            pts = left+[-p for p in left]
            J = sum(1/(x-p)**2 for p in pts)/len(pts)
            err = sum(1/abs(x-p) for p in pts)/len(pts)
            assert J >= sp.Rational(n*n, 4) and err**2 <= J


def differences():
    # Complete homogeneous polynomial formula for the simplex integral
    # of the m-th derivative of x**l, with simplex volume 1/m!.
    for m in range(1, 7):
        nodes = [sp.Rational(1, 2**j) for j in range(1, m+2)]
        poly = sp.Poly(sp.prod(z-a for a in nodes)*(1+z**3), z)
        h = [sp.S.One]+[sp.S.Zero]*4
        for a in nodes:
            for j in range(1, len(h)):
                h[j] += a*h[j-1]
        zero(sum(poly.nth(m+j)*h[j] for j in range(5)))
        # Coalescence, including zero height, by direct substitution.
        zero(poly.nth(m)-sp.diff(poly.as_expr(), z, m).subs(z, 0)/sp.factorial(m))


if __name__ == "__main__":
    for check in (line, normal_orders, separated, kernels, differences):
        check()
        print(check.__name__, "ok")
