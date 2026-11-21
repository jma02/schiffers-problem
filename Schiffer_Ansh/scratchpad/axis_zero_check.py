"""Decimal interval certification of a second downstream axial soft-ball zero.

All decimal interval endpoints are outward-rounded. Python 3 standard library.
"""

from decimal import Decimal as D, getcontext
import math


class I:
    def __init__(self, lo=0, hi=None):
        if isinstance(lo,I) and hi is None:
            self.lo,self.hi=lo.lo,lo.hi
        else:
            self.lo=D(lo)
            self.hi=self.lo if hi is None else D(hi)

    def __add__(self, other):
        if isinstance(other,C):
            return NotImplemented
        a=I(other)
        return I((self.lo+a.lo).next_minus(),(self.hi+a.hi).next_plus())
    __radd__=__add__

    def __neg__(self):
        return I(self.hi.copy_negate(),self.lo.copy_negate())

    def __sub__(self,other):
        if isinstance(other,C):
            return NotImplemented
        return self+(-I(other))

    def __rsub__(self,other):
        return other+(-self)

    def __mul__(self,other):
        if isinstance(other,C):
            return NotImplemented
        a=I(other)
        p=[x*y for x in (self.lo,self.hi) for y in (a.lo,a.hi)]
        return I(min(p).next_minus(),max(p).next_plus())
    __rmul__=__mul__

    def inv(self):
        assert self.hi<0 or self.lo>0
        return I((1/self.hi).next_minus(),(1/self.lo).next_plus())

    def __truediv__(self,other):
        if isinstance(other,C):
            return NotImplemented
        return self*I(other).inv()

    def __rtruediv__(self,other):
        return other*self.inv()

    def square(self):
        a,b=self.lo,self.hi
        return I(0 if a<=0<=b else min(a*a,b*b).next_minus(),
                 max(a*a,b*b).next_plus())

    def absmax(self):
        return max(self.lo.copy_abs(),self.hi.copy_abs())

    def mid(self):
        return (self.lo+self.hi)/2

    def __repr__(self):
        return f"[{self.lo:.11E},{self.hi:.11E}]"


class C:
    def __init__(self,re=0,im=0):
        if isinstance(re,C):
            self.re,self.im=re.re,re.im
        else:
            self.re,self.im=I(re),I(im)

    def __add__(self,other):
        a=C(other)
        return C(self.re+a.re,self.im+a.im)
    __radd__=__add__

    def __neg__(self):
        return C(-self.re,-self.im)

    def __sub__(self,other):
        return self+(-C(other))

    def __rsub__(self,other):
        return C(other)+(-self)

    def __mul__(self,other):
        a=C(other)
        return C(self.re*a.re-self.im*a.im,self.re*a.im+self.im*a.re)
    __rmul__=__mul__

    def inv(self):
        r=(self.re.square()+self.im.square()).inv()
        return C(self.re*r,-self.im*r)

    def __repr__(self):
        return f"{self.re} + i{self.im}"


def sincos(t):
    z=t.square()
    s=a=t
    c=b=I(1)
    for n in range(1,31):
        a=a*(-z)/((2*n)*(2*n+1))
        b=b*(-z)/((2*n-1)*(2*n))
        s=s+a
        c=c+b
    # The first omitted terms at t<=1.1 have modulus below 1e-78.
    tail=I("-1e-78","1e-78")
    return s+tail,c+tail


def hankels(t,nmax):
    sint,cost=sincos(t)
    inv=t.inv()
    y=[-cost*inv,-cost*inv.square()-sint*inv]
    for n in range(1,nmax):
        y.append((2*n+1)*y[n]*inv-y[n-1])
    h=[]
    leading=I(1)
    for n in range(nmax+1):
        total=term=I(1)
        for m in range(1,23):
            term=term*(-t.square())/(2*m*(2*n+2*m+1))
            total=total+term
        # At n=0 the first omitted term is at most 1.1^46/47! < 1e-57.
        j=leading*(total+I("-1e-57","1e-57"))
        h.append(C(j,y[n]))
        leading=leading*t/(2*n+3)
    return h


def field(x,y):
    limit=82
    hx,hy=hankels(x,limit),hankels(y,limit)
    i=C(0,1)
    sn,cs=sincos(y)
    u=C(cs,sn)
    ux=C(0)
    uy=i*u
    uyy=-u
    invy=y.inv()
    invx2=x.inv().square()
    for n in range(limit+1):
        hxi=hx[n].inv()
        b=hxi*hx[n].re
        bp=-i*hxi*hxi*invx2
        h=hy[n]
        hp=(hy[n-1]-(n+1)*invy*h) if n else (i-invy)*h
        hpp=(n*(n+1)*invy.square()-1)*h-2*invy*hp
        fac=(C(1),i,C(-1),-i)[n%4]*(2*n+1)
        u=u-fac*b*h
        ux=ux-fac*bp*h
        uy=uy-fac*b*hp
        uyy=uyy-fac*b*hpp
    # Throughout 1<x<1.063, .0626<y<.063 the four tails are each
    # <= sum_{n>limit} 10^4(n+1)^2 * 19(18.1)^n/(2n-1)!! < 1e-31.
    n=limit+1
    t=I(10**4*(n+1)**2*19)*I("18.1")
    for j in range(2,n+1):
        t=t*I("18.1")/(2*j-1)
    assert (2*t).hi < D("1e-31")
    pad=C(I("-1e-31","1e-31"),I("-1e-31","1e-31"))
    return u+pad,ux+pad,uy+pad,uyy+pad


def inverse_jac(ux,uy):
    a,b,c,d=ux.re.mid(),uy.re.mid(),ux.im.mid(),uy.im.mid()
    det=a*d-b*c
    return [[I(d/det),I(-b/det)],[I(-c/det),I(a/det)]]


def main():
    getcontext().prec=75
    x,y=D("1.0623174417382073"),D(".06261377617183643")
    # Midpoint iteration is only a proposed center for the subsequent
    # interval certificate. Its convergence is not needed as a hypothesis.
    for _ in range(3):
        u,ux,uy,_=field(I(x),I(y))
        inv=inverse_jac(ux,uy)
        step=[(row[0]*u.re+row[1]*u.im).mid() for row in inv]
        x,y=x-step[0],y-step[1]
    x,y=x.quantize(D("1e-23")), y.quantize(D("1e-23"))
    dx,dy=D("1e-17"),D("1e-18")
    box=[I(x-dx,x+dx),I(y-dy,y+dy)]
    u0,ux0,uy0,_=field(I(x),I(y))
    inv=inverse_jac(ux0,uy0)
    _,ux,uy,uyy=field(*box)
    deriv=[[ux.re,uy.re],[ux.im,uy.im]]
    print(f"ka = {x} +/- {dx}, kr = {y} +/- {dy}")
    for r,row in enumerate(inv):
        at_center=row[0]*u0.re+row[1]*u0.im
        gradient=[I(int(r==j))-(row[0]*deriv[0][j]+row[1]*deriv[1][j])
                  for j in range(2)]
        bound=(I(at_center.absmax())+I(dx)*gradient[0].absmax()+
               I(dy)*gradient[1].absmax()).hi
        threshold=(dx,dy)[r]
        print(f"Krawczyk radius {r}: {bound:.5E} < {threshold:.1E}")
        assert bound<threshold
    ratio=uyy*uy.inv()
    assert ratio.im.lo>0 or ratio.im.hi<0
    print("imaginary part of U_yy/U_y:",ratio.im)


if __name__=='__main__':
    main()
