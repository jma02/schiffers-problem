"""Local boundary counts for four independent Dirichlet fields.

Requires sympy and numpy. No auxiliary boundary condition is imposed on
the homogeneous test fields away from the real line.
"""
import itertools as it
from math import prod, gcd
import numpy as np
import sympy as sp


# u=exp(-2i theta). Up to a constant the determinant on the unit circle
# is exp(i*(sum(m)-2)*theta) times the polynomial below.
def coefficients(m):
    c = [0]*(m[2]+m[3]+1)
    for a,b,d,e in it.permutations(range(4)):
        sign = prod(1 if i < j else -1 for i,j in it.combinations((a,b,d,e),2))
        k = sign*m[b]*m[d]*m[e]**2
        c[m[d]] += k
        c[m[d]+m[a]] -= k
    # Exact removal of the six factors (1-u) and the starting power.
    for _ in range(6):
        c = list(it.accumulate(c))
        assert c.pop() == 0
    assert not any(c[:m[0]]) and c[m[0]]*c[-1] != 0
    return c[m[0]:]


def expected(m):
    a,b,c,d = m
    return b-a+d-c-2


def check_unshifted():
    z = sp.symbols("z", real=True)
    counts = [0,0]
    for m in it.combinations(range(1,12),4):
        if gcd(*m) != 1:
            continue
        c = coefficients(m)
        q = sum(k*(z-sp.I)**j*(z+sp.I)**(len(c)-1-j) for j,k in enumerate(c))
        a,b = sp.expand(q).as_real_imag()
        re,im = sp.Poly(a,z),sp.Poly(b,z)
        g = sp.gcd(re,im)
        if g.degree() > 0 and g.count_roots(-sp.oo,sp.oo):
            counts[1] += 1
            continue
        roots = np.roots(c[::-1])
        assert all(abs(abs(w)-1) > 1.e-6 for w in roots)
        n = sum(abs(w)<1 for w in roots)
        assert sum(m)-8-2*m[0]-2*n == expected(m)
        counts[0] += 1
    print("ordinary and exceptional homogeneous counts",counts)


def check_interpolation():
    m = sp.Matrix([1,3,5,7])
    M = sp.diag(*m)
    v = sp.ones(4,1)
    V = sp.Matrix.hstack(v,m,M*m,M**2*m).det()
    a,b,c,d = sp.symbols("a b c d")
    p = a*v+b*m+c*M*m+d*M**2*m
    assert sp.expand(sp.Matrix.hstack(v,m,p,M*m).det()+d*V) == 0
    assert sp.expand(sp.Matrix.hstack(v,m,p,M*p).det().subs(d,0)-c*c*V) == 0
    for j in range(4):
        h = m[j]
        assert sp.sign(prod(h-u for u in m if u != h)) == (-1)**(3-j)


def detour(m,correction):
    # Actual higher-order terms remove a double zero of the leading model.
    # All four rows vanish on the same real axis.
    angles = np.linspace(.001,np.pi-.001,20001)
    z = 0.01*np.exp(1j*angles)
    def col(j):
        values = []
        for i,k in enumerate(m):
            value = prod(range(k-j+1,k+1))*z**(k-j)
            if i == correction:
                value += prod(range(k+2-j,k+2))*z**(k+1-j)
            values.append(value)
        return np.array(values)
    f,dx,h = col(0),col(1),col(2)
    rows = np.stack([f.imag,dx.imag,dx.real,h.imag-1j*h.real],axis=-1)
    Q = np.linalg.det(rows.transpose(1,0,2))
    steps = np.diff(np.unwrap(np.angle(Q)))
    assert max(abs(steps)) < 0.25
    observed = sum(steps)/np.pi
    assert abs(observed-expected(m)) < .02, (m,observed)


if __name__ == "__main__":
    check_interpolation()
    check_unshifted()
    for m,i in [((1,2,4,6),1),((1,3,5,7),0),((2,3,4,6),2),
                ((2,4,5,6),0),((2,4,6,7),0)]:
        detour(m,i)
    print("Boundary polynomial factors, winding and five perturbed rays passed")
