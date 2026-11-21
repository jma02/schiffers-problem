"""Pure integer interval verification of the shifted-potential phase bound."""

from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path
import json


U = 10**16 * 2**16
ONE = (U,U)
ZERO = (0,0)
def datum(text):
    v=Q(str(text))*U
    return v.numerator//v.denominator

def up(a,b):
    return -((-a)//b)

def add(a,b):
    return (a[0]+b[0],a[1]+b[1])

def neg(a):
    return (-a[1],-a[0])

def mul(a,b):
    vals=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]]
    return min(vals)//U,up(max(vals),U)

def qint(q):
    return q.numerator*U//q.denominator,up(q.numerator*U,q.denominator)

def pt(a): return (a,a)

def ratio(a,n): return (a[0]//n,up(a[1],n))

def trig(x):
    assert 0<=x[0]<=x[1]<=9*U
    si=co=ZERO
    term=ONE
    for j in range(65):
        if j%2:
            si=add(si, term if j%4==1 else neg(term))
        else:
            co=add(co, term if j%4==0 else neg(term))
        term=ratio(mul(term,x),j+1)
    return (co[0]-term[1],co[1]+term[1]),(si[0]-term[1],si[1]+term[1])

def atan_small(x):
    total=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(32))
    return total,total+x**65/65

p5=atan_small(Q(1,5)); p239=atan_small(Q(1,239))
pi=(qint(16*p5[0]-4*p239[1])[0],qint(16*p5[1]-4*p239[0])[1])
ar=datum("1.123")
ai=datum("-0.279")
moment=datum(".727")
rho=datum(".4321")
assert ar*ar+ai*ai < datum("1.158")**2
assert datum("1.158")*moment < U*U
tests=[datum(b) for b in (".5",".85","1","1.15","1.5","2.5","3.5","4.5","5","5.5","7","9")]

@lru_cache(maxsize=None)
def residual_at(mid):
    c,s=trig(mul(pt(moment),pt(mid)))
    return add(ONE,add(neg(mul(pt(ar),c)),mul(pt(ai),s))),neg(add(mul(pt(ar),s),mul(pt(ai),c)))

def ceil_root(n):
    root=isqrt(n)
    return root + int(root**2<n)

def verify():
    table=json.loads(Path(__file__).with_name("shifted-equilibrium-duals.json").read_text())
    assert len(table)==64
    total=0
    for j,row in enumerate(table):
        assert len(row)==1+len(tests) and all(v>=0 for v in row)
        weights=[v*(U//10**8) for v in row]
        beta=weights[0]
        active=[(b,wt) for b,wt in zip(tests,weights[1:]) if wt]
        constant=rho-sum(weights)
        c,s=trig(ratio((pi[0]*j,pi[1]*j),32))
        @lru_cache(maxsize=None)
        def left(s0,s1):
            mid=(s0+s1)//2
            re,im=residual_at(mid)
            # The absolute S derivative is at most |alpha|*.727 < 1.
            return add(mul(re,c),mul(im,s))[1]+max(mid-s0,s1-mid)
        def check(s0,s1,v0,v1,depth):
            nonlocal total
            total+=1
            L=left(s0,s1)
            r0=s0+v0
            right=constant+beta*r0//U
            if v1 is None:
                # All V>=v0.  sqrt((R-b)^2+4bV) <= R+b.
                for b,wt in active: right+=wt*r0//(r0+b)
            else:
                r1=s1+v1
                for b,wt in active:
                    den=ceil_root(max((r1-b)**2,(r0-b)**2)+4*b*v1)
                    assert den>0
                    right+=wt*r0//den
            if right>=L: return
            if depth>52:
                raise ArithmeticError((j, s0/U,s1/U,v0/U,None if v1 is None else v1/U,(L-right)/U))
            if v1 is None or s1-s0>=v1-v0:
                mid=(s0+s1)//2
                check(s0,mid,v0,v1,depth+1)
                check(mid,s1,v0,v1,depth+1)
            else:
                mid=(v0+v1)//2
                check(s0,s1,v0,mid,depth+1)
                check(s0,s1,mid,v1,depth+1)
        vbounds=[datum(x) for x in (0,".125",".25",".5",1,2,4,8,16,40)]
        for i in range(9):
            for lo,hi in zip(vbounds,vbounds[1:]+[None]):
                check(i*U,(i+1)*U,lo,hi,0)
    print("Certified 64 supports <= 0.4321 over",total,"rectangles.")

def exp_neg(x):
    # Alternating terms are decreasing throughout the tail at these arguments.
    assert 0<=x<=4
    sm=sum((-x)**j/factorial(j) for j in range(41))
    return sm-x**41/factorial(41),sm

def cutoff_check():
    lo=Q("3.95815"); hi=Q("3.95817")
    assert Q(pi[0],U)**3*2>lo**3 and Q(pi[1],U)**3*2<hi**3
    k=Q(".3635"); m=Q(".934"); a=1/m**2
    D=1-(2+a)*(1-exp_neg(m*k)[0])
    assert D>0
    L=(k/lo)*(1+a*(1-exp_neg(m*hi)[0]))/D
    cos_low=1-(Q(pi[1],U)/64)**2/2
    certificate=Q("1.158")*k/lo+L*Q(".4321")/cos_low
    assert 0<certificate<Q(".9995")
    print("Transfer plus trial < 0.9995.")

if __name__=="__main__":
    verify()
    cutoff_check()
