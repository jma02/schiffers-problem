"""A scalar conormal has fourteen cyclic sign changes for every incidence at k=6.7."""

import os
from pathlib import Path
import runpy
from fractions import Fraction
import numpy as np


def verify():
    os.environ['SCHIFFER_TRILOBE_K']='6.7'
    mod=runpy.run_path(str(Path(__file__).with_name('trilobe-exterior-rings.py')))
    arb,acb,pi,ii=mod['arb'],mod['acb'],mod['pi'],mod['ii']
    N,M,k,bank=mod['N'],mod['M'],mod['k'],mod['bank']
    rnd,Q=mod['rnd'],mod['Q']
    nt,nd=192,440
    grid=mod['trig'](M,nd,True)
    row=np.empty((2*nt,2,nd+1),dtype=np.int64)
    err=arb(0);g=pi/(3*nd);R=arb(3)/25
    for j in range(2*nt):
        theta=pi*j/nt;rho=1+R*(3*theta).cos();kr=k*rho
        h=mod['hankels'](kr);h.append(2*N*h[-1]/kr-h[-2])
        hs=[(n*z/rho-k*v)*w for n,(z,v,w) in enumerate(zip(h,h[1:],mod['den']))]
        J=[kr.bessel_j(n) for n in range(M+2)]
        qd=k*(1+3*kr+kr**2)
        coord=np.zeros((2,nd+1),dtype=np.int64);total=arb(0)
        for f in (0,1):
            trig=(arb.cos if f==0 else arb.sin)
            ct=[trig(n*theta) for n in range(N+1)];ht=[z*c for z,c in zip(hs,ct)]
            coeff=[]
            for m in range(M+1):
                sc=sum(z*bank[f][n][m] for n,z in enumerate(ht))
                qd+=m*m*abs(sc)
                inc=ii**m*(1+(m>0))*ct[m]*(m*J[m]/rho-k*J[m+1]);z=sc+inc
                coeff.append(z);total+=abs(z)
            for l in (0,1):
                vals=np.asarray([rnd(c.real if l==0 else c.imag) for c in coeff],dtype=np.int64)
                coord[l]+=grid[f]@vals
        assert total<100
        row[j]=coord//Q
        # Sonine/recurrence bound for the discarded >= M+1 incident radial orders.
        x=k*(1+R)/2
        import math
        tail=k*(x**M/math.factorial(M)/(1-x/(M+1))+x**(M+1)/math.factorial(M+1)/(1-x/(M+2)))
        assert tail<arb(1)/10**13
        err=err.max(arb(462)/1000000+tail+(2*(M+1)+total+1)/Q+qd*g*g/8)
    print('Per-coordinate pressure transfer, projection and interpolation error',err.str(8),flush=True)
    assert err<arb(4)/1000
    best=np.zeros(nd,dtype=np.int64)
    for b in np.arange(160)*np.pi/160:
        A,B=round(1000*np.cos(b)),round(1000*np.sin(b))
        assert (abs(A)+abs(B))*110*Q<2**63
        v=A*row[:,0,:]+B*row[:,1,:]
        margin=((abs(A)+abs(B))*Q+249)//250
        first=np.zeros(nd,dtype=np.int8);last=first.copy();turns=np.zeros(nd,dtype=np.int32)
        for plus,minus in zip(np.minimum(v[:,:-1],v[:,1:])>margin,np.maximum(v[:,:-1],v[:,1:])< -margin):
            cur=plus.astype(np.int8)-minus.astype(np.int8)
            turns+=(last*cur)<0
            first=np.where(first==0,cur,first);last=np.where(cur!=0,cur,last)
        turns+=(first*last)<0
        best=np.maximum(best,turns)
    print('440 incidence intervals, certified alternating signs',int(best.min()),int(best.max()),flush=True)
    assert best.min()>=14

    # J0(12/5)>0 by a finite alternating-series lower bound, and
    # J1(x)>=x/2(1-x²/8)>0 on (0,12/5], so j_0,1>12/5.
    x=Fraction(12,5);term=Fraction(1);s=term
    for i in range(1,8):
        term*= -x*x/Fraction(4*i*i);s+=term
    assert s>0 and x*x<8
    assert 8*x*x/Fraction(67,10)**2>1+Fraction(3,25)**2/2
    area=8*pi*(arb(12)/5)**2/k**2
    print('Eight nodal domains minimum area',area.str(8),'actual filled area',(pi*(1+R*R/2)).str(8))


if __name__=='__main__':verify()
