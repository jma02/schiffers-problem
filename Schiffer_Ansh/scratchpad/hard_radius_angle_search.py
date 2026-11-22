"""Floating-point search for a signed angular trace certificate. The proof uses integers."""

import math
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


def estimate(q,L,s,b,mu=np.linspace(-1,1,121)):
    er=np.exp(-1j*q)
    delta=q*q/s**2
    beta=1-delta
    eta=1-s/np.tan(s)
    coeffs=[]
    gnorm=realnorm=kernel=centerbound=0.
    lead=1.
    for ell in range(19):
        cc=2*ell+1
        a,bb=1.,1.
        vals=[1.]
        weights=[1.]
        for p in range(1,ell+1):
            m=ell-p+1
            a*=2*m/(p*(ell+m))
            bb*=2*m/((2*m-1)*p*(ell+m))
            vals.append(a)
            weights.append(bb)
        order=np.arange(ell+1)
        h=np.dot(vals,(-1j*q)**order)
        hL=np.dot(vals,(-1j*q*L)**order)
        sq=abs(h)**2
        gamma=1+ell-np.dot(weights*order,q**(2*order))/sq
        g=1j**ell*lead*er/h
        if ell==0:
            g+=b*(1j*q-1+q*q/6)
        pole=gamma-eta*delta
        if min(pole,beta)<=0:
            return -100,-100
        gnorm+=cc*abs(g)**2/pole
        realnorm+=cc*g.real**2/pole
        trans=np.exp(1j*(L-1)*q)*hL/h/L**(ell+1)
        jj=term=1.
        for r in range(1,12):
            term*=-q*q/(2*r*(2*ell+2*r+1))
            jj+=term
        c=g/(2*pole)-1j**ell*lead*jj/cc+(b if ell==0 else 0.)
        coeffs.append(cc*(c*trans).real)
        centerbound+=cc*abs(c*trans)
        kernel+=cc*abs(trans)**2/pole
        lead*=q/cc
    minpole=1-eta*delta
    egrad=b*b*q**4/(45*beta)
    eb=abs(b)*q*q/(6*math.sqrt(minpole))
    rad=(math.sqrt(gnorm+egrad+eb**2+2*eb*math.sqrt(realnorm))+eb)/2
    err=rad*math.sqrt(kernel)
    signed=(np.cos(L*q*mu)+np.polynomial.legendre.legval(mu,coeffs)).min()-err
    return signed,1-centerbound-err


def split(q,L,mu=np.linspace(-1,1,161)):
    beta=1-4*q*q/math.pi**2
    arr=[]
    lead=1.
    for ell in range(22):
        a=bb=1.
        coeff=[1.]
        weights=[1.]
        for p in range(1,ell+1):
            m=ell-p+1
            a*=2*m/(p*(ell+m))
            bb*=2*m/((2*m-1)*p*(ell+m))
            coeff.append(a)
            weights.append(bb)
        p=np.arange(ell+1)
        h=np.dot(coeff,(-1j*q)**p)
        hL=np.dot(coeff,(-1j*q*L)**p)
        sq=abs(h)**2
        gamma=ell+1-np.dot(weights*p,q**(2*p))/sq
        sigma=q*lead**2/sq
        trans=np.exp(1j*(L-1)*q)*hL/h/L**(ell+1)
        g=1j**ell*lead*np.exp(-1j*q)/h
        if ell==0:
            g+=1j*q-1+q*q/6
        jj=term=1
        for r in range(1,12):
            term*=-q*q/(2*r*(2*ell+2*r+1))
            jj+=term
        incident=1j**ell*lead*jj/(2*ell+1)-(ell==0)
        arr.append([gamma,sigma,trans,g,incident])
        lead*=q/(2*ell+1)
    gamma,sigma,tr,g,inc=np.array(arr).T
    gamma,sigma=gamma.real,sigma.real
    n=2*np.arange(len(g))+1
    wt=n/gamma
    norm=lambda f: math.sqrt(np.dot(wt,abs(f)**2))
    h=math.sqrt(norm(g)**2+q**4/20+q*q/3*norm(g.real))
    fullrad=h/(2*beta)
    v=g/(2*beta*gamma)
    h0=1-1j*q-q*q/6
    v0=g[0]/h0
    dm=q*q/abs(h0)*(1/6+h/beta/math.sqrt(20))
    rc=g.real-sigma*v.imag
    rc[0]=0
    ds=np.max(sigma[1:]/gamma[1:])*fullrad
    bh=1-(q/1.85)**2
    bx=q*q*(abs(1+v0.real)+dm)
    eb=bx/(6*math.sqrt(gamma[1]))
    e2=bx**2/45+eb**2
    rrad=(math.sqrt(norm(rc)**2+e2+2*eb*norm(rc))+eb+2*ds)/(2*bh)
    vreal=rc/(2*bh*gamma)
    cs=vreal+1j*v.imag-inc
    cs[0]=v0-inc[0]
    known=np.polynomial.legendre.legval(mu,n*(cs*tr).real)
    rh=np.sqrt(np.dot(wt[1:],tr[1:].real**2))*rrad
    ih=np.sqrt(np.dot(wt[1:],tr[1:].imag**2))*fullrad
    positive=min(np.cos(q*L*mu)+known)-abs(tr[0])*dm-rh-ih
    cs=v-inc
    cs[0]=v0-inc[0]
    rad=fullrad+q*q/(12*beta)
    outgoing=abs(tr[0])*dm+np.dot(n,abs(cs*tr))+np.sqrt(np.dot(wt[1:],abs(tr[1:])**2))*rad
    return positive,1-outgoing


if __name__=="__main__":
    for q in [.625,.7,.75,.8,.825,.85,.875,.9,.925,.95,1.]:
        values=[(min(split(q,L)),L,*split(q,L)) for L in np.arange(1.3,2.21,.025)]
        print(q,max(values))
        if q in [.625,.7]:
            raw=[min(estimate(q,L,1.05,1.0)) for L in np.arange(1.35,1.95,.05)]
            print("  single full-complex trace ball, best margin:",max(raw))
