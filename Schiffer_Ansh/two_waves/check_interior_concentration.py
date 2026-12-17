"""Finite algebra checks for interior concentration. Requires sympy."""
import sympy as sp
from itertools import product


def ranks():
    x, y, z = sp.symbols('x y z')
    mono = [x*x, y*y, z*z, x*y, y*z, x*z]
    harmonic = [x*x-z*z, y*y-z*z, x*y, y*z, x*z]
    # Substitution x=(1-t^2)/(1+t^2), y=2t/(1+t^2), z=1.
    t = sp.symbols('t')
    vals = {x:1-t**2,y:2*t,z:1+t**2}
    M = sp.Matrix([[sp.expand(f.subs(vals)).coeff(t,i) for f in mono]
                   for i in range(5)])
    assert M.rank() == 5
    assert M*sp.Matrix([1,1,-1,0,0,0]) == sp.zeros(5,1)
    cols = [[sp.expand(f.subs(z,0)).coeff(x,i).coeff(y,2-i)
             for f in harmonic] for i in range(3)]
    assert 5-sp.Matrix(cols).rank() == 2
    print("The cone leaves one quadratic. A plane leaves two traceless quadratics.")


def midpoints():
    centers = [sp.Matrix(a) for a in product((-1,0,1), repeat=3)
               if sum(v*v for v in a) <= 1]
    for Q in [sp.diag(1,-1,0), sp.diag(1,1,-2), sp.diag(-1,-2,3)]:
        candidates = []
        for m in range(1,20):
            x = sp.Matrix([2*m,2, m*m])/(m*m+2)
            assert x.dot(x)==1
            mids = [(x+z)/2 for z in centers]
            if all(w.dot(w)<1 and w.dot(Q*w) != 0 for w in mids):
                candidates.append(x)
        assert len(candidates) >= 3
    print("Simultaneous interior midpoint checks passed")


def energy():
    r, s = sp.symbols('r s', positive=True)
    f = sp.log(r/s**2)/(-sp.log(s))
    assert sp.simplify(f.subs(r,s**2)) == 0
    assert sp.simplify(f.subs(r,s)) == 1
    val = sp.integrate(r*sp.diff(f,r)**2,(r,s**2,s))
    assert sp.simplify(val+1/sp.log(s)) == 0
    assert sp.limit(val,s,0,dir='+') == 0
    print("Transverse cutoff energy per angular unit is 1/abs(log s)")


if __name__ == "__main__":
    ranks()
    midpoints()
    energy()
