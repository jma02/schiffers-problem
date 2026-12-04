"""Exterior zero-free circles for all incidences at the fixed soft trilobe, k=8."""

import json
import math
import sys
import os
from functools import lru_cache
from pathlib import Path
import numpy as np

try:
    from flint import arb,acb,ctx
except ModuleNotFoundError:
    for p in Path(__file__).resolve().parents:
        loc=p/'.publication'/'beam-validation-deps'
        if loc.is_dir():
            sys.path.insert(0,str(loc));break
    from flint import arb,acb,ctx


ctx.prec=144
pi=arb.pi(); ii=acb(0,1); Q=2**26; probe=2**20
frequency=os.environ.get('SCHIFFER_TRILOBE_K','8')
assert frequency in ('8','6.7')
k=arb(8) if frequency=='8' else arb(67)/10
bankfile='trilobe-incidence-coeffs.json' if frequency=='8' else 'trilobe-incidence-67-coeffs.json'
data=json.loads(Path(__file__).with_name(bankfile).read_text())
N=data['radial_degree']; M=data['incident_degree']
bank=[]
for f in ('cos','sin'):
    bank.append([[acb(float.fromhex(x),float.fromhex(y)) for x,y in zip(re,im)] for re,im in zip(data[f+'_re'],data[f+'_im'])])


def hankels(x):
    h=[acb(x.bessel_j(j),x.bessel_y(j)) for j in (0,1)]
    tx=2/x
    for i in range(1,N): h.append((i*tx)*h[-1]-h[-2])
    return h


den=[(arb(22)/25)**n/h for n,h in enumerate(hankels(k))]


def rnd(z):
    i=round(float(z)*Q)
    assert abs(z-arb(i)/Q)<arb(1)/Q
    return i


@lru_cache(None)
def trig(degree,nt,sixth):
    step=pi/(3*nt) if sixth else 2*pi/nt
    angles=[step*j for j in range(nt+1)]
    ans=[]
    for func in (arb.cos,arb.sin):
        v=np.asarray([[rnd(func(a*n)) for n in range(degree+1)] for a in angles],dtype=np.int64)
        assert np.abs(v).max()<=Q
        ans.append(v)
    return ans


def coefficients(r,include_plane):
    x=k*r
    J=math.ceil(2*float(x.upper())+36) if include_plane else 0
    dn,dm=max(N,J),max(M,J)
    co=np.zeros((2,2,dn+1,dm+1),dtype=np.int64)
    h=hankels(x)
    l1,bt,bd=arb(0),arb(0),arb(0)
    B=[]
    for n in range(J+1):
        B.append(ii**n*(1+(n>0))*x.bessel_j(n) if include_plane else acb(0))
    for f in range(2):
        for n in range(dn+1):
            for m in range(M+1 if n<=N else 0):
                a=h[n]*den[n]*bank[f][n][m]
                s=abs(a);l1+=s;bt+=n*n*s;bd+=m*m*s
                if n==m and n<=J and (f==0 or n>0): a+=B[n]
                co[f,0,n,m],co[f,1,n,m]=rnd(a.real),rnd(a.imag)
        for n in range(M+1,J+1):
            co[f,0,n,n],co[f,1,n,n]=rnd(B[n].real),rnd(B[n].imag)
    if include_plane:
        l1+=2*sum(abs(v) for v in B)
        bt+=x*x+x;bd+=x*x+x
        tail=2*(x/2)**(J+1)/math.factorial(J+1)/(1-x/(2*(J+2)))
        assert tail<arb(1)/10**10
    assert l1<100
    # At both contractions rounding the trigonometric factor costs at most
    # L1/Q. Rounding input coefficients, intermediate columns, and both
    # final components is paid separately, including coefficients rounded to 0.
    err=(2*l1+2*(N+1)*(M+1)+2*(J+1)+2*(dm+1)+2)/Q+arb(2)/probe+arb(1)/10**10
    assert 110*Q*Q<2**63
    return co,err,bt,bd,l1


def grid_values(co,nt,nd):
    dn,dm=co.shape[-2:]; a=trig(dn-1,nt,False); b=trig(dm-1,nd,True)
    out=[]
    for j in range(2):
        v=0
        for f in range(2):
            re=a[f]@co[f,j]//Q
            # These absolute sums bound ALL dot-product partial sums before rounding.
            assert max(sum(abs(int(i)) for i in row) for row in co[f,j].T)<110*Q
            assert max(np.sum(np.abs(re),axis=1))<110*Q
            v=v+re@b[f].T
        out.append(v//(Q*Q//probe))
    return out


def certify_ring(r):
    inc=r<7
    co,err,bt,bd,l1=coefficients(r,inc)
    nt,nd=(1536,288) if inc else (288,72)
    u,v=grid_values(co,nt,nd)
    physical=arb(2)/100000
    interpolation=(bt*(2*pi/nt)**2+bd*(pi/(3*nd))**2)/8
    error=err+physical+interpolation
    if inc:
        def low(a):
            return np.minimum(np.minimum(a[:-1,:-1],a[1:,:-1]),np.minimum(a[:-1,1:],a[1:,1:]))
        margin=arb(int(np.max([low(u),low(-u),low(v),low(-v)],axis=0).min()))/probe
        assert margin>error,(r,margin,error,bt,bd)
    else:
        assert max(np.abs(u).max(),np.abs(v).max())<100*probe
        margin=1-arb(int((u*u+v*v).max())).sqrt()/probe
        error+=err  # Both fixed-point coordinate errors can affect the modulus.
        assert margin>error,(r,margin,error)
    return float((margin-error).lower())


def far_cap(r):
    # For r>=r0 use monotone moduli with the incidence weights still combined.
    # A 1D fixed-direction grid and a mean-value bound on the angular weights
    # furnish a uniform sum of absolute outgoing radial modes below one.
    L=1024; h=hankels(k*r)
    # The full incidence circle reduces only after ALSO rotating the receiver;
    # the sum of absolute coefficients is not rotation invariant, so use full D.
    D=trig(M,6*L,False); upper=np.zeros(6*L+1,dtype=np.int64)
    extra=arb(0)
    for n in range(N+1):
        factor=h[n]*den[n]
        for f in (0,1):
            c=[factor*z for z in bank[f][n]]
            x=D[f]@np.asarray([rnd(v.real) for v in c],dtype=np.int64)
            y=D[f]@np.asarray([rnd(v.imag) for v in c],dtype=np.int64)
            # Floor to a coarse integer scale, then compute ceil sqrt exactly.
            x=x//(Q*Q//probe);y=y//(Q*Q//probe)
            assert max(abs(x).max(),abs(y).max())<50*probe
            # Conversion of exact small integer sqrt input to double is used only
            # to propose the integer upper endpoint, checked in int64 next.
            sq=x*x+y*y
            root=np.ceil(np.sqrt(sq.astype(float))).astype(np.int64)+1
            assert np.all(root*root>=sq)
            upper+=root
            extra+=2*(M+1+sum(abs(v) for v in c))/Q+arb(2)/probe+pi/(6*L)*sum(m*abs(v) for m,v in enumerate(c))
    bound=arb(int(upper.max()))/probe+extra+arb(2)/100000
    assert bound<1,bound
    return bound


def run():
    low=1.
    for j in range(124):
        r=arb(29)/20+arb(j)/4
        margin=certify_ring(r);low=min(low,margin)
        if j%10==0: print('ring',j,'r',float(r),'worst certified margin',low,flush=True)
    end=arb(29)/20+arb(123)/4
    print('all rings passed, min lower margin',low,'outer uniform cap',far_cap(end).str(8),flush=True)


if __name__=='__main__':run()
