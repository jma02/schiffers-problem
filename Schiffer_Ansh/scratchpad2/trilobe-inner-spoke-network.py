"""Certified incident-dependent near-wall path network on 1+.12 cos(3 theta), k=8."""
import math
import runpy
from pathlib import Path
import numpy as np

D=runpy.run_path(str(Path(__file__).with_name('trilobe-all-incidences-conormal.py')))
arb,acb,pi,I,C,N,M,scale,hankel,k=[D[key] for key in ('arb','acb','pi','I','C','N','M','scale','hankel','k')]
from flint import acb_mat

R=arb(29)/20; t=arb(3)/25; ns=300; nd=660; a=96; Q=D['DEN']; G=Q**2; E=D['EPS'];tiny=arb(1)/10**12


def tails():
    # The divided field is the integral of the partial radial derivative on the straight complex radial segment.
    hmax=R-(1-t); q=k*(1-t-hmax*(arb(1).cosh()-1)/2);y=k*hmax*arb(1).sinh()/2
    B=[2*y.exp()+2/(pi*q)]*2
    for n in range(1,N+1):B.append(2*n/q*B[-1]+B[-2])
    H=k*y.exp()
    for n in range(N+1):H+=k/2*(B[abs(n-1)]+B[n+1])*abs(scale[n])*sum(abs(C[f][n][m]) for f in ('cos','sin') for m in range(M+1))
    rtail=2*H*(-arb(a+1)).exp()/(1-(-arb(1)).exp());x=k/2*R
    dtail=k*(x**M/math.factorial(M)/(1-x/(M+1))+x**(M+1)/math.factorial(M+1)/(1-x/(M+2)))
    assert rtail+(2*a+1)*dtail<tiny
    print('rectangle truncation error',float((rtail+(2*a+1)*dtail).upper()),flush=True)
    return dtail


def native_bound():
    # The all-incidence residual and radial barrier satisfy |w-w0| <= .000462 h for h<=.1.
    # Above .1 the outer-face Green bound and the identical source distances give |w|+F0 <= .05 A.
    err,_,_=D['check_envelopes'](); assert err<arb(462)/10**6
    return arb(462)/10**6


def polar_ray(j,trigs,dtail,threshold):
    th=2*pi*j/48; r0=1+t*(3*th).cos(); hmax=R-r0
    angular=[[(n*th).cos() for n in range(N+1)],[(n*th).sin() for n in range(N+1)]]
    weights=acb_mat([[C[f][n][m]*angular[p][n] for p,f in enumerate(('cos','sin')) for m in range(M+1)] for n in range(N+1)])
    h0=hankel(k*r0,N+1);radial=[];reg=[]
    for s in range(ns+1):
        disp=hmax*(1-(pi*s/ns).cos())/2;r=r0+disp
        ht=h0 if s==0 else hankel(k*r,N+1)
        row=[(n*h0[n]/r0-k*h0[n+1] if s==0 else (ht[n]-h0[n])/disp) for n in range(N+1)]
        radial.append([row[n]*scale[n] for n in range(N+1)])
        jr=[]
        for m in range(M+1):
            v=row[m].real
            if not v.rad()<arb(1)/10**12:
                v=(m*(k*r0).bessel_j(m)/r0-k*(k*r0).bessel_j(m+1)) if s==0 else ((k*r).bessel_j(m)-(k*r0).bessel_j(m))/disp
            jr.append(v)
        reg.append([(1+(m>0))*I**m*jr[m]*angular[p][m] for p in (0,1) for m in range(M+1)])
    modal=acb_mat(radial)*weights+acb_mat(reg)
    older=prev=None;keep=np.ones(2*nd,dtype=bool); mins=None
    h=pi/ns;g=pi/nd
    for s in range(ns+1):
        vals=[modal[s,m] for m in range(2*(M+1))]
        ca=np.array([[D['rounded'](v.real),D['rounded'](v.imag)] for v in vals],dtype='int64').T
        assert sum(abs(int(v)) for v in ca[0])<200*Q and sum(abs(int(v)) for v in ca[1])<200*Q
        row=ca@trigs
        assert np.max(np.abs(row))<52*G and 416*G<2**63
        assert arb(2*(M+1)+200)/Q+dtail<E
        dd=D['maxsecond'](np.roll(row,1,axis=1)-2*row+np.roll(row,-1,axis=1));assert arb(dd)/G+8*E<1200*g**2,(j,s,'inc')
        if older is not None:
            dd=D['maxsecond'](older-2*prev+row);assert arb(dd)/G+8*E<60*h**2,(j,s,'x')
        if s==1 or s==ns:
            dd=D['maxsecond'](2*(row-prev));assert arb(dd)/G+8*E<60*h**2
        if prev is not None:
            corners=np.stack([prev,row,np.roll(prev,-1,axis=1),np.roll(row,-1,axis=1)])
            lower=np.maximum(np.min(corners,axis=0).max(axis=0),-np.max(corners,axis=0).min(axis=0))
            for sign in (1,-1):
                d=corners[:,0,:]+sign*corners[:,1,:];raw=np.maximum(np.min(d,axis=0),-np.max(d,axis=0));lower=np.maximum(lower,7*(raw//10))
            keep&=lower>threshold
            mins=lower.copy() if mins is None else np.minimum(mins,lower)
        older,prev=prev,row
    print('ray',j,'eligible incidence cells',int(keep.sum()),'of',2*nd,'min projection',int(mins.min())/G,flush=True)
    return keep


def main():
    dtail=tails();phys=native_bound();h=pi/ns;g=pi/nd
    bx=1-arb(5)/24*(a*h)**2-(M*g)**2/8;bd=1-arb(5)/24*(M*g)**2-(a*h)**2/8
    assert bx>0 and bd>0
    inter=h*h*(60+4*tiny/h**2)/bx/8+g*g*(1200+4*tiny/g**2)/bd/8+2*tiny
    thresh=G//90+1
    print('trial interpolation bound',float(inter.upper()),'physical divided value on marked rays exceeds',float((arb(thresh)/G-2*E-inter-phys).lower()),flush=True)
    assert arb(thresh)/G-2*E-inter-phys>arb(1)/1000
    table=np.array(D['incidence_grid'](nd),dtype='int64').reshape(2*(M+1),2*nd)
    good=np.array([polar_ray(j,table,dtail,thresh) for j in range(9)])
    maxgap=0
    for i in range(2*nd):
        rays=[]
        for j in range(48):
            signed=(j+8)%16-8; turns=(j-signed)//16; idx=(i-turns*(2*nd//3))%(2*nd)
            if signed<0: idx=(-idx-1)%(2*nd)
            if good[abs(signed),idx]:rays.append(j)
        maxgap=max(maxgap,max(y-x for x,y in zip(rays,rays[1:]+[rays[0]+48])))
    area=pi*(R**2-(1-t)**2)*maxgap/48
    print('max ray spacing in units of 2pi/48',maxgap,'area upper bound for every inner network cell',float(area.upper()),flush=True)
    assert area<pi*(arb(24)/10)**2/k**2


if __name__=='__main__':main()
