"""Certify sign-resolved conormal violations for the three degree-16 columns in 323."""

import json
import sys
from fractions import Fraction as F
from importlib import import_module
from math import factorial
from pathlib import Path

import numpy as np

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
columns = import_module('278-columns')
old = columns.old
Iv, Cx, const = columns.Iv, columns.Cx, columns.const
trig = columns.w.wall.trig
pi = columns.bounds(columns.w.trace.PI)
R = F(19, 8)
order = 28
window_order = 32

def exact_column(row):
    # Enclose every adjustment in the optical-root bracket used in 323.
    x = old.CAP + F(row['gap'])
    assert F.from_float(float(x)) == x
    free = [Cx(const(F(u, 2**75)), const(F(v, 2**75))) for u, v in row['free']]
    free[0] = free[0] + Iv(-2**-29, 2**-29)
    nmax = 1 + len(free)
    H = [z[0] for z in old.joint.extended.extended_hankel(np.array([float(x)]), nmax+1)]
    p = [z*(1 if n == 0 else 2) for n,z in enumerate(H[:nmax+1])]
    hp = [-H[1]] + [(H[n-1]-H[n+1])*0.5 for n in range(1,nmax+1)]
    q = [(h/const(x)-z*const(F(n*n)/x**2))*(1 if n == 0 else 2)
         for n,(h,z) in enumerate(zip(hp,H))]
    sn, cs = trig(const(x))
    u = -Cx(cs,sn)-sum((y*z for y,z in zip(p[2:],free)),Cx(Iv(0)))
    yy = -sum((y*z for y,z in zip(q[2:],free)),Cx(Iv(0)))
    det = p[0]*q[1]-p[1]*q[0]
    return [(u*q[1]-yy*p[1])/det, (yy*p[0]-u*q[0])/det, *free]


def trace_polynomials(row):
    b = exact_column(row)
    H = [Cx(columns.bounds(j),columns.bounds(y))
         for j,y in columns.w.trace.bessel_rows(R,len(b))]
    J = [columns.bounds(columns.w.trace.j_interval(n,R)) for n in range(order+2)]
    sn,cs = trig(Iv(4)); phase = Cx(cs,sn)
    f,g = [],[]
    for n in range(order+1):
        wt = 1 if n == 0 else 2
        z = Cx(J[n]).timesi(n)
        dz = Cx(-J[1] if not n else (J[n-1]-J[n+1])*0.5).timesi(n)
        if n < len(b):
            z = z + b[n]*H[n]
            dh = -H[1] if not n else (H[n-1]-H[n+1])*0.5
            dz = dz + b[n]*dh
        f.append((phase*z).re*wt)
        g.append((phase*dz).re*wt)
    # |J_n(R)| <= (R/2)^n/n! in these tails by alternating series.
    # The derivative recurrence costs at most the two adjacent tails.
    assert 4*(R/2)**order/factorial(order) < F(1,2**65)
    return f,g


def window():
    m = window_order
    c = [F(m+1-abs(n),m+1) for n in range(-m,m+1)]
    d = [sum(c[j]*c[n+2*m-j] for j in range(2*m+1) if 0<=n+2*m-j<=2*m)
         for n in range(2*m+1)]
    J = [columns.bounds(columns.w.trace.j_interval(n,R)) for n in range(2*m+2)]
    K,L = [],[]
    for n,dn in enumerate(d):
        lam = const(F(n)/R)-J[n+1]/J[n]
        _,cs = trig(Iv(1.75*n))
        weight = cs*const((1 if n == 0 else 2)*dn/d[0])
        K.append(weight)
        L.append(weight*lam)
    return K,L


def product(a,b):
    c = [Iv(0) for _ in range(len(a)+len(b)-1)]
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            h=x*y*0.5
            c[i+j] = c[i+j]+h
            c[abs(i-j)] = c[abs(i-j)]+h
    return c


def arc_mass(coeff, lo, hi):
    """Integral with measure dtheta/pi on the angular interval pi*[lo,hi]."""
    n=Iv(np.arange(1,len(coeff)))
    w = (trig(pi*n*hi)[0]-trig(pi*n*lo)[0])/(pi*n)
    co = Iv([x.lo for x in coeff[1:]],[x.hi for x in coeff[1:]])
    return coeff[0]*(hi-lo)+old.joint.isum(co*w)


def check(row, K, L, tolerance=0.):
    f,g = trace_polynomials(row)
    A,B = product(K,g),product(L,f)
    integrand = [u-v for u,v in zip(A,B)]
    mag = sum((Iv(v.mag()) for v in integrand),Iv(0))
    boundary_error = 2**-65 + tolerance
    error = sum((Iv(v.mag()) for v in K+L),Iv(0))*boundary_error
    # Only cells containing an unresolved trace zero need interval subdivision.
    # Integrate exactly over maximal unions of strictly positive cells.
    pos=[]; uncertain=0
    ids=np.array([0]); norder=Iv(np.arange(len(f))[:,None])
    fvec=Iv(np.array([v.lo for v in f])[:,None],np.array([v.hi for v in f])[:,None])
    last_level = 30 if not tolerance else 23
    for level in range(last_level + 1):
        scale=2.0**(-level)
        angles=Iv((pi*(ids*scale)).lo,(pi*((ids+1)*scale)).hi)
        cs=trig(angles*norder)[1]
        a=fvec*cs
        vals=old.joint.isum(Iv(a.lo.T,a.hi.T))+Iv(-boundary_error,boundary_error)
        pos.extend((float(i*scale),float((i+1)*scale)) for i in ids[vals.lo>0])
        ids=ids[(vals.lo<=0)&(vals.hi>=0)]
        if level==last_level:
            uncertain=len(ids)*scale
        else:
            ids=np.concatenate([2*ids,2*ids+1])
    arcs=[]
    for lo,hi in sorted(pos):
        if arcs and arcs[-1][1]==lo:
            arcs[-1]=(arcs[-1][0],hi)
        else:
            arcs.append((lo,hi))
    total=sum((arc_mass(integrand,lo,hi) for lo,hi in arcs),Iv(0))
    rem=(mag*uncertain+error).hi
    result=total+Iv(-rem,rem)
    assert result.hi < (-0.065 if tolerance else -0.075)
    print(f"{row['a']}: at tolerance {tolerance:g}, sign-resolved conormal mean in [{result.lo:.8f},{result.hi:.8f}]")

if __name__=='__main__':
    columns.w.wall.verify_constants()
    assert columns.w.trace.j_interval(0,R)[0]>0 and R<F(12,5)
    K,L=window()
    for row in json.loads((directory/'323-native-columns.json').read_text()):
        check(row,K,L)
        check(row,K,L,2**-20)
