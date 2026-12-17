"""Checks for single-wave Laurent exteriors in dimensions two and four."""
import sympy as sp
import mpmath as mp


def algebra():
    a, t, z, h, y, X, Y = sp.symbols("a t z h y X Y")
    d = sp.diff(a/(z-a), a)
    assert sp.simplify(d-z/(z-a)**2) == 0
    lam = sp.Symbol("lambda")
    term = sp.exp(z*X-lam*Y/z)
    double = sp.diff(term, z).subs(z, a).subs(lam, -a*a)
    assert sp.simplify(double-(X-Y)*sp.exp(a*(X+Y))) == 0
    p = 1-(h*sp.exp(-y)+sp.exp(y)/h)/2
    for s in [sp.I, -sp.I]:
        assert p.subs({h:s,y:0}) == 1
        assert sp.diff(p,y).subs({h:s,y:0}) == s
        assert sp.diff(2-p,y).subs({h:s,y:0}) == -s
    for l in range(1,8):
        # The jump multiplier at a pole of order l after factoring
        # sqrt(t)*exp(-t*p)*t**(l-1) is polynomial in the inverse t.
        b = sp.symbols("b0:"+str(l))
        total = sum(b[j]*(-t)**j/sp.factorial(j) for j in range(l))
        poly = sp.Poly(sp.cancel(total.subs(t,1/z)*z**(l-1)), z)
        assert poly.degree() == l-1
        assert poly.eval(0) == b[-1]*(-1)**(l-1)/sp.factorial(l-1)
    print("Horizontal transform, double residue and jump ratios passed")


def shifted():
    mp.mp.dps = 45
    for b in [-3, -1, 0, 1, 3]:
        A = abs(b)+3
        for l in (1,2):
            f = lambda v: mp.exp((A+1j*v)**2/2)/(A+b+1j*v)**l
            g = lambda u: mp.exp(-b*u-u*u/2)*u**(l-1)
            value = mp.quad(f, [-20,-10,-5,0,5,10,20])/(2*mp.pi)
            target = mp.quad(g, [0,3,10,30])/mp.sqrt(2*mp.pi)
            assert target > 0 and abs(target-value)<mp.mpf("1e-31")
    print("Both shifted contour moments passed")


if __name__ == "__main__":
    algebra()
    shifted()
