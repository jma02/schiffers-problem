"""Probe the relative forward phase after co-rotating receiver and incidence."""
import importlib.util
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("co",here/"cubic-corotating-sectors.py")
c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)
p=c.p

def main():
    m=np.arange(-92,93);l=p.modes
    w=np.exp(2j*np.pi*np.arange(1024)/1024)
    a=np.fft.fft(p.base.near_scatter(2.7*w,p.src,p.coeff),axis=0)[m%len(w)]/len(w)
    # For the compact physical transverse interval evaluate a direct,
    # translated trigonometric sum in the receiver coordinate.
    nang=256; transverse=np.linspace(-2.3,2.3,241)
    rr=np.r_[2.7,np.arange(2.75,6,.05),np.arange(6,20,.1),np.arange(20,65,.4)]
    h=p.base.m.hankels(rr,92);h/=h[:1].copy()
    lo=[]
    for i,r in enumerate(rr):
        f=np.zeros((len(m),nang),complex)
        f[np.arange(len(m))[:,None],(m[:,None]-l[None,:])%nang]=a*h[i,abs(m),None]
        b=np.fft.ifft(f,axis=1)*nang
        phi=np.arcsin(transverse/r)
        v=np.exp(1j*phi[:,None]*m)@b
        rel=v*np.exp(-16j*r*np.cos(phi))[:,None]
        idx=np.unravel_index(np.argmin(abs(1-rel)),rel.shape)
        lo.append((float(abs(1-rel[idx])),r,transverse[idx[0]],idx[1]*2*np.pi/nang))
    for r1,r2 in [(2.7,3),(3,4),(4,6),(6,10),(10,20),(20,30),(30,40),(40,50),(50,65)]:
        print("minimum relative field",r1,r2,min(x for x in lo if r1<=x[1]<r2))
if __name__=="__main__":
    main()
