"""Certified front-normal total-field zero for the 10:1 sound-soft ellipse."""
from math import pi
import numpy as np
from front_ray_search import green
from front_ray_kernels import grid,hankel


B=.1                       # true mathematical semiminor radius is 1/10
P=12
N=400
Q0,Q1=25/8,103/32


def initialize():
    # The initializer need not be certified. The exact binary coefficients
    # it produces define a continuous family of outgoing approximations.
    f=(1-B*B)**.5
    mu=np.arctanh(B)
    def pts(n,ph,a,b):
        t=2*pi*(np.arange(n)+ph)/n
        return np.column_stack([a*np.cos(t),b*np.sin(t)])
    src=pts(N,.13,f*np.cosh(.25*mu),f*np.sinh(.25*mu))
    wall=pts(2*N,.28,1,B)
    angles=pi*np.arange(P+1)/P
    cos=np.cos(angles[:,None]*np.arange(P+1))
    weights=[]
    for k in 3.75+.5*np.cos(angles):
        w=np.linalg.lstsq(green(wall,src,k),-np.exp(-1j*k*wall[:,1]),rcond=1e-14)[0]
        weights.append(w)
    return src,np.linalg.solve(cos,np.asarray(weights))


def phase(x):
    """exp(i*x), for |x|<=.43 or 3<x<4, absolute error <4e-15."""
    sign=np.where(x>2.,-1.,1.)
    y=np.where(x>2.,x-np.pi,x)
    assert np.max(abs(y))<.6
    c=np.ones_like(y)
    s=np.ones_like(y)
    y2=y*y
    for n in range(10,0,-1):
        c=1-y2*c/((2*n-1)*(2*n))
        s=1-y2*s/(2*n*(2*n+1))
    return sign*(c+1j*y*s)


def weights(C,Nphi,j):
    cp,_=grid(Nphi,np.asarray(j)[...,None]*np.arange(P+1))
    return cp@C


def check():
    src,C=initialize()
    sx,sy=src.T
    norm=1.00001*float(np.sum(abs(C)))+1e-12
    ordernorm=1.00001*float(np.sum(np.arange(P+1)[:,None]*abs(C)))+1e-12
    print(f'coefficient bounds {norm:.6g}, {ordernorm:.6g}',flush=True)
    assert norm<250 and ordernorm<250
    # Every source is strictly inside the confocal ellipse obtained on
    # |w|=.935 for z=.55*w+.45/w. Large slack covers float rounding here.
    r=.935
    assert np.max((sx/(.55*r+.45/r))**2+(sy/(.55*r-.45/r))**2)<.99999
    # Also check the real separation required for a uniform complex-k bound.
    # Sources are in the contracted ellipse; its distance to the physical
    # boundary is >= 1-(.55*r+.45/r) > .004.
    assert 1-(.55*r+.45/r)>.004

    nt,nphi=2048,128
    ix=np.arange(nt)
    ct,st=grid(nt,ix)
    x,y=ct,B*st
    dist=np.sqrt((x[:,None]-sx)**2+(y[:,None]-sy)**2)
    err=0.
    # A k-distance product differs from its true grid value by <=2e-14.
    # Family weights use the exact grid cosine. The l1 weight error is
    # <= (2e-15+8(P+1)u)*sum|C_lj| < 2e-14*sum|C_lj|.
    # The matrix product has at most 8N u*sum|G_j w_j| absolute error.
    for j in range(nphi//2+1):
        k=3.75+.5*grid(nphi,np.array(j))[0]
        w=weights(C,nphi,j)
        h=hankel(k*dist)
        signal=(.25j*h)@w+phase(-k*y)
        # The global |H0'|<=200 from the rational kernel table is usable
        # but wasteful. For z>=.4, |H0'|<5 by Nicholson and its value at
        # .4. For the remaining entries bound the sum of moduli of its two
        # real components by 200. Kernel value has complex error <2e-13.
        slope=np.where(k*dist>.40001,5.,200.)
        kerr=(2e-13+2e-14*slope)@abs(w)
        doterr=(8*N*2**-53)*(abs(h)@abs(w))
        allerr=.25*(kerr+doterr)+2e-14*norm*(.25*np.max(abs(h))+1e-13)+2e-14
        err=max(err,float(np.max(abs(signal)+allerr)))
    print(f'certified sample residual {err:.7g}',flush=True)
    # Reconstruct each variable by the de la Vallee Poussin kernel,
    # norm <=3; estimates and tail constants derived in front-ray-zero.md.
    n,m=680,40
    rad=.94
    ftail=2e8*rad**(n+1)/(1-rad)
    dtail=2e8*rad**(n+1)*((n+1)/(1-rad)+rad/(1-rad)**2)
    ktail=2e27*np.exp(-2*(m+1))/(1-np.exp(-2))
    F0=3*(3*err+4*ftail)+4*ktail
    F1=3*(3*n*(err+ftail)+dtail)+4*ktail
    phys=170*F0+370*F1
    print(f'F0 {F0:.7g}, F1 {F1:.7g}, physical error {phys:.7g}',flush=True)
    assert phys<.006

    def target(ks,ws,qs):
        z=np.sqrt((ks[:,None]*sx)**2+(qs[:,None]+ks[:,None]*(B-sy))**2)
        val=-.25j*np.sum(hankel(z)*ws,axis=1)*phase(ks*B+qs)
        # All real arguments exceed 3. The same real-kernel and binary
        # arithmetic bounds as above, with ample slack, give 1e-8.
        return val
    # At will: |H0|,|H1|<1 on z>=3; see the rational checks in the note.
    # Thus |R_q|<sum|C|/2 and |R_phi|<(sum l|C_l|+2sum|C_l|)/4.
    Mq=16384
    qs=Q0+(Q1-Q0)*np.arange(Mq+1)/Mq
    for j in (0,nphi//2):
        k=3.75+.5*grid(nphi,np.array(j))[0]
        w=weights(C,nphi,j)
        vals=[]
        for qt in np.array_split(qs,64):
            vals.append(target(np.full(len(qt),k),w[None,:],qt).real)
        v=np.concatenate(vals)
        extra=phys+1e-8+(Q1-Q0)*norm/(2*Mq)
        print(f'k={k:g}, real range [{v.min()-extra:.6f},{v.max()+extra:.6f}]',flush=True)
        assert v.min()-extra>1 if j==0 else v.max()+extra<1
    M=65536
    for q in (Q0,Q1):
        vals=[]
        for js in np.array_split(np.arange(M//2+1),128):
            ks=3.75+.5*grid(M,js)[0]
            ws=weights(C,M,js)
            vals.append(target(ks,ws,np.full(len(js),q)).imag)
        v=np.concatenate(vals)
        extra=phys+1e-8+(ordernorm+2*norm)*2*pi/(4*M)
        print(f'q={q:g}, imaginary range [{v.min()-extra:.6f},{v.max()+extra:.6f}]',flush=True)
        assert v.max()+extra<0 if q==Q0 else v.min()-extra>0


if __name__=='__main__': check()
