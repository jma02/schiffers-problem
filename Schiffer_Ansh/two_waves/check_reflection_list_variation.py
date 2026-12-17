"""Check list variations and the cubic obstruction. Requires SymPy."""
import sympy as sp

x, theta, K, h, a, p, v = sp.symbols("x theta K h a p v", nonzero=True)
b = -p/a
mu = b/a
D, B, E, F, L1, L3, L4, m, c = sp.symbols("D B E F L1 L3 L4 m c")


def signed_variation(sign):
    # Differentiate 1/(T-h-theta-K/(T-h)) in the shifted T.
    y = sp.Symbol("y")
    psi = y + theta*y**2 + (theta**2+K)*y**3
    shift = x/(1-h*x)
    der = (-y**2*sp.diff(psi, y)).subs(y, shift)
    ratio = (1+2*sign*b*v*shift)/(1+2*sign*b*v*x)
    P = sp.series(der*ratio, x, 0, 5).removeO().expand()
    return p*sum(k*sp.factorial(n)/(sign*a)**(n+1)
                 for (n,), k in sp.Poly(P, h).terms())


def test_variation():
    diff = (signed_variation(1)-signed_variation(-1))/(2*b)
    assert sp.simplify(diff - x**2-2*theta*x**3
                       - (3*(theta**2+K)+6/a**2+2*mu*v)*x**4) == 0
    eps, q, xi, pole, a0, b0 = sp.symbols("eps q xi pole a0 b0")
    inv = pole + eps/(a0*(xi-q))
    assert sp.cancel(q+eps/(a0*(inv-pole))-xi) == 0
    assert sp.cancel((a0*inv+b0)-(a0*pole+b0)-eps/(xi-q)) == 0
    # Edge terms in a finite sum with the same frozen endpoints.
    u = sp.symbols("u:6")
    z = sp.symbols("z:6")
    transfers = sum((u[i+1]-u[i-1])*z[i] for i in range(1, 5))
    edges = sum(u[i+1]*z[i]-u[i]*z[i+1] for i in range(5))
    assert sp.expand(transfers-edges+u[1]*z[0]-u[-2]*z[-1]) == 0


def test_translation():
    y = x/(m+D*x+L1*x**2+L3*x**4+L4*x**5)
    phi = 2*v*y+B*y**2+E*y**3+F*y**4
    coef = sp.series(phi, x, 0, 5).removeO().expand().coeff(x, 4)
    I = F-3*D*E+4*v*D**3
    assert sp.cancel(m**4*coef.subs(B, 2*v*D)-I) == 0
    I = I.subs(D, B/(2*v))
    for _ in range(3):
        I = (sp.diff(I, B) + 2*theta*sp.diff(I, E)
             + (3*(theta**2+K)+c)*sp.diff(I, F))
    assert sp.cancel(I-3/v**2) == 0


def test_pole():
    r, b1, b2, u1, u2, w1, w2 = sp.symbols("r b1 b2 u1 u2 w1 w2")
    f0 = r/x + a + p*x
    delta = (b1-b2)+(u1-u2)*x+(w1-w2)*x**2
    form = f0*sp.diff(delta, x)-delta*sp.diff(f0, x)
    assert sp.expand(form).coeff(x, -2).expand() == r*b1-r*b2


if __name__ == "__main__":
    test_variation()
    test_translation()
    test_pole()
    print("Passed: signed response, inverse prefix, edge sum, translated cubic, three derivatives, pole.")
