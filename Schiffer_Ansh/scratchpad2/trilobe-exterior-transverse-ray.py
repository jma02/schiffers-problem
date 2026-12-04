"""One nonzero transverse path to all reporting rings at every incidence."""

import runpy
from pathlib import Path
import numpy as np


def verify():
    mod=runpy.run_path(str(Path(__file__).with_name('trilobe-exterior-rings.py')))
    arb,pi,Q,probe=mod['arb'],mod['pi'],mod['Q'],mod['probe']
    M,N,bank,kfreq=mod['M'],mod['N'],mod['bank'],mod['k']
    rnd,hankels=mod['rnd'],mod['hankels']
    nd=300; trig=mod['trig'](M,nd,True)
    out=np.zeros((2,N+1,nd+1),np.int64)
    l1=arb(0); scale=arb(22)/25
    for j in range(2):
        for n in range(N+1):
            theta=[pi*i/(3*nd)+pi/2 for i in range(nd+1)]
            for f in (0,1):
                aa=[(scale**n)*((v.real if j==0 else v.imag)) for v in bank[f][n]]
                l1+=sum(abs(a) for a in aa)
                row=trig[f]@np.array([rnd(a) for a in aa],dtype=np.int64)//Q
                th=np.array([rnd((n*t).cos() if f==0 else (n*t).sin()) for t in theta],dtype=np.int64)
                out[j,n]+=row*th//Q
    assert l1 < 100 and np.max(np.sum(np.abs(out),axis=1)) < 100*Q
    E=2*(4*(N+1)*(M+3)+8*l1+2*N+4)/Q+arb(3)/probe
    # Two-dimensional tensor interpolation of S alone. Incident is exactly 1.
    r0=arb(29)/20; hb=hankels(kfreq*r0)
    hb.append(2*N*hb[-1]/(kfreq*r0)-hb[-2]);hb.append(2*(N+1)*hb[-1]/(kfreq*r0)-hb[-2]);hb=list(map(abs,hb))
    dr=arb(0);dd=arb(0)
    for n in range(N+1):
        for f in (0,1):
            for m in range(M+1):
                c=abs(mod['den'][n]*bank[f][n][m]);dd+=(n+m)**2*hb[n]*c
                dr+=kfreq**2/4*(hb[abs(n-2)]+2*hb[n]+hb[n+2])*c
    step=arb(1)/32; itp=(dr*step**2+dd*(pi/(3*nd))**2)/8
    real_error=arb(2)/100000
    assert E+itp+real_error<arb(20)/100,(E,itp,real_error)
    largest=0
    base=hankels(kfreq)
    for k in range(985):
        r=r0+step*k; hh=[v/b for v,b in zip(hankels(kfreq*r),base)]
        re=np.array([rnd(v.real) for v in hh],dtype=np.int64)
        im=np.array([rnd(v.imag) for v in hh],dtype=np.int64)
        v=(re@out[0]-im@out[1])//(Q*Q//probe)
        w=(im@out[0]+re@out[1])//(Q*Q//probe)
        assert max(np.max(abs(v)),np.max(abs(w)))<100*probe
        largest=max(largest,int((v*v+w*w).max()))
    bound=arb(largest).sqrt()/probe+E+itp+real_error
    print('Roundoff, bilinear ray interpolation',E.str(7),itp.str(7))
    print('Full ray scattered modulus bound through final radius',bound.str(9))
    assert bound<1


if __name__=='__main__':verify()
