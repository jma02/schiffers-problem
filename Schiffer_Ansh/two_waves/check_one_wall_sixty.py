"""Check equations (1)-(10) and the frequency count in one-wall-sixty-degree-crossing.md.

Run with Python 3.9+ and SymPy. The two entries in a pair represent
x + y*i*sqrt(3), except inside curve(), which uses ordinary real/imaginary
parts for log F'. All order computations are symbolic.
"""

from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from math import prod

import sympy as sp

n, u, m, V, W, r, j, D, z, C, H, I8 = sp.symbols("n u m V W r j D z C H I8")


def mul(a, b):
    x, y = a
    z, w = b
    return (x*z - 3*y*w, x*w + y*z)


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def scale(c, a):
    return (a[0]*c, a[1]*c)


unit = (Q(1), Q(0))
zero = (Q(0), Q(0))
omega = (-Q(1, 2), -Q(1, 2))
phases = [unit, omega, mul(omega, omega)]
coeff = {1:(1, 0), 2:(u, 0), 3:(V, W), 4:(-m, 0), 5:(r, j),
         6:(z, D), 7:(0, C), 8:(H, I8)}


def defect(M):
    """Expand (5)-(6) before inserting chart coefficients.

    A state has exponents i+e*n and l+(1-e)*n, two lists rx and ry
    of coefficient indices, denominator offsets den and a rational pair c.
    A term at shift M-1 cannot reach M, since p+q >= 2.
    """
    result = defaultdict(lambda: zero)
    words = [(0, 0, s, (), (), (), scale(2*s-1, unit)) for s in [0, 1]]
    while words:
        i, l, e, rx, ry, den, c = words.pop()
        for p in range(1, M-i-l):
            for q in range(1, M-i-l-p+1):
                a, b = i+p, l+q
                shift = a+b
                if shift == M-1:
                    continue
                x = tuple(sorted(rx+(p,)))
                y = tuple(sorted(ry+(q,)))
                ds = den + ((a if e else b),)
                assert not den or ds[-1] > den[-1]
                value = scale(-Q(12, b if e else a), c)
                w = add(phases[b%3], (-1, 0))
                if shift == M:
                    key = (x, y, ds)
                    result[key] = add(result[key], mul(w, value))
                    continue
                words.append((a, b, e, x, y, ds, value))
                if shift%3:
                    # |omega^shift - 1|^2 = 3.
                    h = add(phases[-shift%3], (-1, 0))
                    beta = scale(Q(1, 3), mul(w, h))
                else:
                    beta = (Q(1, 2), 0)
                dx = mul(add(beta, (-1, 0)), value)
                dy = scale(-1, mul(beta, value))
                words.append((shift, 0, 1, x, y, ds, dx))
                words.append((0, shift, 0, x, y, ds, dy))
    return {k:v for k,v in result.items() if v != zero}


def evaldefect(M, coeff):
    """Insert (4), scale by (2 sqrt(3))^M, clear denominators and divide by n."""
    @lru_cache(None)
    def mon(x, y):
        g = unit
        for seq, sign in [(x, 1), (y, -1)]:
            for p in seq:
                a, b = coeff[p]
                g = mul(g, (a, sign*b))
                for _ in range(p-1):
                    g = mul(g, (3, -sign))
        return g

    imag = defaultdict(lambda: 0)
    real = defaultdict(lambda: 0)
    for (x, y, ds), a in defect(M).items():
        left, right = mul(mon(x, y), a)
        imag[ds] += right
        real[ds] += left

    def clear(items):
        total = sum(sp.expand(c) * prod(n+t for t in range(1, M) if t not in ds)
                    for ds, c in items.items())
        return sp.expand(total/n)

    return clear(real), clear(imag)


def curve():
    """Compute signed curvature derivatives on the real ray."""
    h = sp.sqrt(3)
    c = [(1, 0)]
    for p in range(2, 6):
        a = coeff[p]
        for _ in range(p-1):
            a = mul(a, (h/2, -h/6))
        c.append((sp.expand(a[0]), sp.expand(h*a[1])))

    def cmul(p, q):
        return (p[0]*q[0]-p[1]*q[1], p[0]*q[1]+p[1]*q[0])

    # log F' by differentiating F' = exp(log F').
    log = [(0, 0)]
    for i in range(1, len(c)):
        val = c[i]
        for q in range(1, i):
            val = add(val, scale(-sp.Rational(q, i), cmul(log[q], c[i-q])))
        log.append(tuple(map(sp.expand, val)))

    # Inverse speed exp(-Re log F').
    v = [1]
    for i in range(1, len(c)):
        v.append(sp.expand(-sum(sp.Rational(q, i)*log[q][0]*v[i-q]
                                for q in range(1, i+1))))
    f = [val[1] for val in log]
    ks = []
    for _ in range(4):
        f = [sp.expand(sum(v[q]*(i+1-q)*f[i+1-q] for q in range(i+1)))
             for i in range(len(f)-1)]
        ks.append(sp.factor(f[0].subs({r:5*m*u/16, V:3*m*u/4-u**2/4})))
    return ks


def check():
    real, imag = evaldefect(9, coeff)
    assert real == 0
    # The common denominator was prod(n+1,...,n+8).
    # Remove (n+3)(n+6) and (2 sqrt(3))^9/sqrt(3).
    A = sp.cancel(imag.subs({r:5*m*u/16,V:3*m*u/4-u**2/4})/((n+3)*(n+6)*41472))
    Y = sp.Symbol("Y")
    P = sp.rem(A,n**2+9*n-Y,n)
    assert n not in P.free_symbols and sp.degree(P,Y)<=2
    assert sp.expand(A-P.subs(Y,n*(n+9))) == 0
    values = {
        -8: 3*(600*D-1260*I8-390*W*m+65*W*u+252*j*u)/10,
        -14: 3*(360*C*u+420*D-210*W*m+21*W*u**3+91*W*u+168*j*u)/14,
        -20: 3*(90*W*m+30*W*u**3+65*W*u-72*j*m-12*j*u)/10,
    }
    for x,v in values.items():
        assert sp.expand(P.subs(Y,x)-v)==0
    print("Verified the three values of the quadratic for symbolic n.")

    k0,k1,k2,k3=curve()
    h=sp.sqrt(3)
    assert k0 == -u/2
    assert sp.expand(W-(k1/h+3*m*u/4-u**2))==0
    assert sp.expand(6*m*(1+u**2)-(k2+h*u*k1+5*u**3))==0
    B = 15*W*m*u-21*W*u**2+3*(-80*W**2+15*m**2*u**2-98*m*u**3-90*m*u+74*u**4)/8
    assert sp.expand(k3/h-B+12*j)==0
    stationary = {W:3*m*u/4-u**2}
    assert sp.expand(k1.subs(stationary))==0
    lam=sp.Symbol("lam")
    t=u**2
    assert sp.expand(k2.subs(stationary).subs(m,lam*u)-u*(6*(1+t)*lam-5*t))==0
    J = W*(90*m+30*u**3+65*u)/(72*m+12*u)
    value=k3.subs(j,J).subs(stationary).subs(m,lam*u)
    expected=5*h*t*(-108*(t+2)*lam**2+(54*t+6)*lam+39*t+52)/(4*(6*lam+1))
    assert sp.cancel(value-expected)==0
    flat=expected.subs(lam,5*t/(6*(1+t)))
    assert sp.cancel(flat-5*h*t*(9*t**3+30*t**2+148*t+52)/(4*(t+1)*(6*t+1)))==0
    print("Verified all curvature identities and the stationary case.")


def frequencies():
    t, p, L, R, lam = sp.symbols("t p L R lam")
    v = p + 3*lam/4
    G = (6*lam+1)*(t*((15*lam-21)*v + 3*(-80*v**2+15*lam**2-98*lam+74)/8-R)
                   -270*lam/8) - (90*lam+30*t+65)*v
    assert sp.degree(sp.expand(G),lam)<=2
    J = sp.cancel((1+t)**2*G.subs(lam,L*t/(1+t)))
    assert sp.degree(J,t)<=3
    assert J.subs(t,0)==-65*p
    assert J.subs({p:0,t:-1})==45*L**2
    assert sp.expand(J.subs({p:0,L:0})-t*(1+t)**2*(sp.Rational(111,4)-R))==0
    print("Verified the cubic frequency test and its exception.")


if __name__ == "__main__":
    check()
    frequencies()
