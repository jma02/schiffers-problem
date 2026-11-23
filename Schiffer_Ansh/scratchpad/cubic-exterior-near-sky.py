"""Explore the whole exterior from the true wall to the radius-2.7 anchor."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import importlib.util
from pathlib import Path
import numpy as np

root=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("pilot",root/"cubic-exterior-modal-pilot.py")
p=importlib.util.module_from_spec(spec);spec.loader.exec_module(p)

def main():
    nang=256
    theta=2*np.pi*np.arange(nang)/nang
    z=p.base.m.frame(nang);normal=np.angle(z)
    unit=z/abs(z);alpha=theta.copy();dir=np.exp(1j*alpha)
    dot=np.real(unit[:,None]*np.conj(dir))
    transverse=np.abs(np.imag(unit[:,None]*np.conj(dir)))
    cut=[45,60,70,75,85,90,105,120,135,150,165,175]
    masks=[dot<=np.cos(k*np.pi/180) for k in cut]
    sig=(p.coeff@np.exp(-1j*p.modes[:,None]*alpha))
    init=p.base.near_scatter(z,p.src,sig)
    results=[(100,None,None,None,100) for _ in cut]
    for g in np.r_[.0001,.001,.005,np.arange(.01,1.001,.01)]:
        pts=z+g*(2.7*unit-z)
        sc=p.base.near_scatter(pts,p.src,sig)
        total=np.exp(16j*np.real(pts[:,None]*np.conj(dir)))-sc
        intensity=(abs(init)**2-abs(sc)**2)/g
        for j,mask in enumerate(masks):
            v=np.where(mask,intensity,1e20)
            i,k=np.unravel_index(np.argmin(v),v.shape)
            score=min(results[j][-1],np.min(np.where(mask,abs(total)/g,1e20)))
            if v[i,k]<results[j][0]:results[j]=v[i,k],g,theta[i],alpha[k],score
            else:results[j]=(*results[j][:-1],score)
    for angle,value in zip(cut,results):
        print("minimum normalized intensity and full quotient",angle,value,flush=True)
if __name__=="__main__":
    main()
