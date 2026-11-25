"""Explore outgoing angle, radius and incidence in a plane-wave-relative frame."""
import importlib.util
import os
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("pilot",here/"cubic-exterior-modal-pilot.py")
p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p)

def main():
    n=256; w=np.exp(2j*np.pi*np.arange(1024)/1024)
    sc=p.base.near_scatter(2.7*w,p.src,p.coeff)
    mm=np.arange(-102,103)
    a=np.fft.fft(sc,axis=0)[mm%len(w)]/len(w)
    rs=np.r_[2.7,np.arange(2.75,4,.05),np.arange(4,10,.1),np.arange(10,62,.5)]
    hh=p.base.m.hankels(rs,102)
    hh/=hh[:1].copy()
    m=mm[:,None];l=p.modes[None,:]
    phi=np.arange(n)*2*np.pi/n; phi=np.minimum(phi,2*np.pi-phi)
    sectors=np.array([0,5,10,15,20,25,30,35,45,60,75,90,120,135,150,165])*np.pi/180
    last=np.zeros(len(sectors))
    envelopes=[]
    for i,r in enumerate(rs):
        c=a*hh[i,abs(mm),None]
        f=np.zeros((n,n),complex)
        f[m%n,(m-l)%n]=c
        val=np.fft.ifft2(f)*n*n
        envelope=np.max(abs(val),axis=1)
        maxima=np.array([max(envelope[phi>=s]) for s in sectors])
        last=np.where(maxima>=.97,r,last)
        envelopes.append(maxima)
        if i in (0,25,85,188):
            print("radius",r,"moment first, second fixed/co-moving",*[round(np.sum(abs(c)*abs(q)**v),3) for v in (1,2) for q in (l,m-l)],flush=True)
            print("sector peaks",np.round(maxima,4),flush=True)
    print("azimuth exclusion thresholds (degrees, last sampled R with |S|>.97)")
    for a,r in zip(sectors*180/np.pi,last):print(round(a),round(r,2),flush=True)
    np.savez(here/"cubic-corotating-sector-pilot.npz",radii=rs,angles=sectors,envelopes=envelopes)

if __name__=="__main__":
    main()
