"""Rational 1D separated Dirichlet spectral bounds for the eleventh ellipse level."""
from fractions import Fraction as F
from math import factorial,lcm
from functools import lru_cache
from sys import argv

pi=(F('3.14159265358'),F('3.14159265360'))
u0=(F('.54930614433'),F('.54930614434'))
k=(F('10.572'),F('10.574'))
q=(3*k[0]**2/16,3*k[1]**2/16)
M=100
S=1000


def down(x,scale=S):
    return F((x*scale).__floor__(),scale)


def up(x,scale=S):
    return -down(-x,scale)


@lru_cache(None)
def trig(z,radial):
    # Approximate at an exact rational center. All calls have |z|<7. For
    # cosh the argument is <1.2, so all relevant derivatives there are <3.
    z2=z*z*(1 if radial else -1)
    term=F(1); total=F(1)
    for n in range(1,21):
        term*=z2/((2*n-1)*2*n)
        total+=term
    assert 3*F(7)**41/factorial(41)<F(1,10**11)
    return down(total,10**8)


def potentials(n,left,right,radial):
    lo=[]; hi=[]
    span=right[1]-left[0]
    qm=(q[0]+q[1])/2
    for i in range(n):
        t=F(2*i+1,2*n)
        zl=2*((1-t)*left[0]+t*right[0])-span/n
        zh=2*((1-t)*left[1]+t*right[1])+span/n
        z=down((zh+zl)/2,10**5)
        assert max(abs(zl),abs(zh),abs(z)) < (F('1.2') if radial else F(7))
        partial=trig(z,radial)
        # cos has Lipschitz constant 1 globally, cosh has constant 2 here.
        err=max(abs(zh-z),abs(zl-z))*(2 if radial else 1)+F(2,10**8)
        v=2*qm*partial*(-1 if radial else 1)
        e=2*q[1]*err+(q[1]-q[0])*(2 if radial else 1)
        lo.append(down(v-e)); hi.append(up(v+e))
    return lo,hi


def inertia(diag,off):
    # Determinant Sturm recurrence. Isolated zero leading minors ignored;
    # for an irreducible tridiagonal, neighboring minors have opposite signs.
    den=lcm(off.denominator,*[x.denominator for x in diag])
    e=int(off*den)**2
    prev=1; cur=int(diag[0]*den)
    last=1; count=0
    for i in range(len(diag)):
        if cur:
            sign=1 if cur>0 else -1
            count+=sign!=last; last=sign
        if i+1<len(diag):
            prev,cur=cur,int(diag[i+1]*den)*cur-e*prev
    assert cur!=0
    return count


class Sector:
    def __init__(self,n,left,right,ends,radial=False):
        self.n=n; self.ends=ends
        lmin=right[0]-left[1]; lmax=right[1]-left[0]
        self.lowkin=down(n*n/lmax**2)
        self.hikin=up(n*n/lmin**2)
        self.vlo,self.vhi=potentials(n,left,right,radial)
        assert min(self.vlo)>-M

    def upper_count(self,t):
        # Cell averages with even/odd reflection at N/D ends.
        kin=self.lowkin; n=self.n
        y=t+M
        assert 0<y<kin*pi[0]**2
        inflated=y/(1-y/(kin*pi[0]**2))
        diag=[2*kin+v+M-up(inflated) for v in self.vlo]
        diag[0]+=kin*(1 if self.ends[0]=='D' else -1)
        diag[-1]+=kin*(1 if self.ends[1]=='D' else -1)
        return inertia(diag,-kin)

    def lower_count(self,t):
        # Linear finite elements. Upper lumped potential for V+M>=0;
        # the generalized mass for the spectral threshold is exact.
        kin=self.hikin; n=self.n; y=t+M
        diag=[2*kin+(self.vhi[i-1]+self.vhi[i])/2+M-2*y/3 for i in range(1,n)]
        if self.ends[0]=='N': diag.insert(0,kin+(self.vhi[0]+M)/2-y/3)
        if self.ends[1]=='N': diag.append(kin+(self.vhi[-1]+M)/2-y/3)
        return inertia(diag,-kin-y/6)

    def ranges(self,count,accuracy=F(1,8)):
        # All requested one-dimensional eigenvalues are in (-80,800).
        out=[]
        for i in range(1,count+1):
            pair=[]
            for get in (self.upper_count,self.lower_count):
                lo=-80;hi=800
                assert get(F(lo))<i and get(F(hi))>=i
                while hi-lo>1:
                    mid=(lo+hi)//2
                    if get(F(mid))>=i: hi=mid
                    else: lo=mid
                low=F(lo); high=F(hi)
                while high-low>accuracy:
                    mid=(low+high)/2
                    if get(mid)>=i: high=mid
                    else: low=mid
                pair.append(low if len(pair)==0 else high)
            out.append(pair)
        return out


def fixed(value):
    v=F(value)
    return v,v


def show(n):
    for ends in ['ND','DD']:
        s=Sector(n,fixed(0),u0,ends,True)
        print('radial',ends,s.ranges(3))
    half=(pi[0]/2,pi[1]/2)
    s=Sector(n,fixed(0),half,'ND')
    print('quarter angular ND',s.ranges(4))


def constants():
    def arctan(z):
        a=sum((-1)**j*z**(2*j+1)/(2*j+1) for j in range(18))
        return a,a+z**37/37
    a,b=arctan(F(1,5)); c,d=arctan(F(1,239))
    assert pi[0]<16*a-4*d and 16*b-4*c<pi[1]
    # log(sqrt(3))=atanh(1/2).
    z=F(1,2); v=sum(z**(2*j+1)/(2*j+1) for j in range(22))
    assert u0[0]<v and v+z**45/(45*(1-z*z))<u0[1]


def certify():
    constants()
    half=(pi[0]/2,pi[1]/2)
    radial=[Sector(500,fixed(0),u0,t,True) for t in ['ND','DD']]
    r=[s.ranges(2,F(1,32)) for s in radial]
    assert all(s.upper_count(F(60))<=2 for s in radial)
    assert 2*q[1]<60
    quarter=Sector(100,fixed(0),half,'ND')
    a=quarter.ranges(4)
    assert r[0][1][0]+a[0][0]>0
    assert r[0][0][1]+a[1][1]<0 and r[0][0][0]+a[3][0]>0
    print('The odd-even zero-energy pair uses first ND radial, third quarter angular.')
    h=Sector(650,fixed(0),u0,'ND',True).ranges(1,F(1,32))[0]
    hl,hh=-h[1],-h[0]
    brackets=[(F('.782'),F('.794')),(F('1.205'),F('1.217'))]
    for j,(left,right) in enumerate(brackets):
        s=Sector(500,fixed(0),fixed(left),'ND')
        t=Sector(500,fixed(0),fixed(right),'ND')
        assert s.upper_count(hh)<=j and t.lower_count(hl)>=j+1
        print('angular zero',j+1,'in',float(left),float(right))
    lengths=[brackets[0][1],pi[1]-brackets[0][0],brackets[1][1],pi[1]-brackets[1][0],pi[1]/2]
    totals=[]
    for length in lengths:
        counts=[]
        for i,ends in enumerate(['ND','DD']):
            angular=Sector(360,fixed(0),fixed(length),ends)
            counts.extend(angular.upper_count(-r[i][j][0]) for j in range(2))
        totals.append(sum(counts))
        print('half chamber angle <=',float(length),'separated counts',counts,'total',sum(counts))
    assert totals==[1,9,3,7,5]
    print('Every single cut has at most ten eigenvalues including equality.')


if __name__=='__main__':
    if len(argv)>1:
        show(int(argv[1]))
    else:
        certify()
