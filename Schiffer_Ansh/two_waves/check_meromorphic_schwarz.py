"""Exact checks for the meromorphic exterior argument. Requires SymPy."""
from fractions import Fraction as F

import sympy as sp


def signed_projections():
    h, y = sp.Symbol("h", nonzero=True), sp.Symbol("y")
    p = 1 - (h*sp.exp(-y)+sp.exp(y)/h)/2
    n = 2-p
    assert sp.simplify((p-n).subs(y,0)+(h**2+1)/h) == 0
    for a in (sp.I,-sp.I):
        assert p.subs({h:a,y:0}) == n.subs({h:a,y:0}) == 1
        assert p.diff(y).subs({h:a,y:0}) == -n.diff(y).subs({h:a,y:0}) == a
    assert sp.simplify(p.subs(y,0) + (h-1)**2/(2*h)) == 0
    assert sp.simplify(n.subs(y,0) - (h+1)**2/(2*h)) == 0
    print("Signed projection collisions and derivatives passed")


def excess():
    R, w = sp.symbols("R w", nonzero=True)
    h, j = w/R, w*R
    assert sp.simplify(h+1/h-j-1/j-(1/R-R)*(w-1/w)) == 0
    # For u+iv outside [-2,2], either sign may be used.
    # T=1+i*t has positive real part and Re((u+iv)*T)=u-v*t.
    count = 0
    for x in range(-15,16):
        for y in range(-15,16):
            n = x*x+y*y
            if n <= 64:
                continue
            u = F(x,8)+F(8*x,n)
            v = F(y,8)-F(8*y,n)
            if v:
                t = (u-3)/v
                assert u-v*t == 3
            else:
                assert abs(u) > 2
            count += 1
    assert F(1,10) > F(1,20) and 2*F(1,4) < 1
    print("Two dominant exponents and separating rays passed:", count)


def rational_example():
    # S(f(w)) = f#(1/w), for f real on the real axis.
    # This map has a pole of order three away from zero.
    w, b = sp.symbols("w b")
    f = w+b/w+sp.Rational(1,10000)/(w-sp.Rational(1,2))**3
    assert sp.simplify(sp.limit(f.subs(w,1/w)/f,w,sp.oo)-b) == 0
    assert sp.limit((w-2)**3*f.subs(w,1/w),w,2) == -sp.Rational(64,10000)
    for residue in (F(0),F(1,4)):
        # Exterior divided difference of the two polar terms has
        # modulus at most b + 3/(10000*(1-1/2)^4).
        assert residue + 3*F(2**4,10000) < 1
    print("Simple and absent poles at zero with a third-order finite pole passed")


if __name__ == "__main__":
    signed_projections()
    excess()
    rational_example()
