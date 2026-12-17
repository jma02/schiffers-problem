"""Symbolic checks for no-closed-walls-in-a-paraxial-limit.md."""
import sympy as sp


def polynomials():
    s, t, a = sp.symbols("s t a", real=True)
    I = sp.I
    # The series for exp(t*z+i*s*(sqrt(1+a^2*z^2)-1)/a^2)
    # solves the exact equation. Differentiate in z and compare coefficients.
    nmax = 12
    coeff = {1: t}
    for j in range(1, nmax//2+1):
        coeff[2*j] = I*s*sp.binomial(sp.Rational(1, 2), j)*a**(2*j-2)
    poly = [sp.Integer(1)]
    for n in range(1, nmax+1):
        pn = sum(sp.binomial(n-1, b-1)*sp.factorial(b)*c*poly[n-b]
                 for b, c in coeff.items() if b <= n)
        pn = sp.expand(pn)
        poly.append(pn)
        assert sp.expand(pn.diff(t, 2)+2*I*pn.diff(s)+a*a*pn.diff(s, 2)) == 0
        terms = sp.Poly(pn, s, t).terms()
        assert max(2*j+l for (j, l), c in terms) == n
        top = sum(c*s**j*t**l for (j, l), c in terms if 2*j+l == n)
        assert sp.expand(top - pn.subs(a, 0)) == 0
        assert top.subs(s, 0) == t**n
        f = sp.Poly(top.subs(s, 1), t, extension=I)
        g = sp.Poly(sp.conjugate(top).subs(s, 1), t, extension=I)
        assert sp.gcd(f, g).monic().as_expr() == t**(n % 2)
        assert sp.gcd(f, f.diff()).degree() == 0
        assert sp.gcd(sp.Poly(pn, t, s, a, extension=I),
                      sp.Poly(sp.conjugate(pn), t, s, a, extension=I)).monic().as_expr() == t**(n % 2)
    print("Paraxial and exact polynomial equations, root multiplicities and gcds through", nmax)


def scales():
    s, t, h, r = sp.symbols("s t h r", positive=True)
    a = h/r
    p = sp.Function("p")(s, t)
    carrier = sp.exp(sp.I*s/a**2)
    w = carrier*p
    lp = p.diff(t, 2) + 2*sp.I*p.diff(s) + a**2*p.diff(s, 2)
    assert sp.simplify((w.diff(t, 2)+a**2*w.diff(s, 2)+w/a**2)/carrier-lp) == 0
    assert sp.simplify(r**2*(p.diff(t, 2)/r**2 + 2*sp.I*p.diff(s)/r**2
                             + h**2*p.diff(s, 2)/r**4) - lp) == 0
    assert sp.simplify(a**2*sp.conjugate(w)*w.diff(s)
                       - sp.I*sp.conjugate(p)*p - a**2*sp.conjugate(p)*p.diff(s)) == 0
    print("Carrier, scaling and flux identities passed")


if __name__ == "__main__":
    polynomials()
    scales()
