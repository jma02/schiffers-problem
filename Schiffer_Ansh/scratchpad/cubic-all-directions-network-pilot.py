"""Sample paired barrier curves for the frozen all-incidence model.

The chord minima are numerical diagnostics, not certified continuum bounds.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"

import importlib.util
from pathlib import Path
import sys
import numpy as np

base=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('candidate',base/'cubic-oval-angular-sensitivity.py')
candidate=importlib.util.module_from_spec(spec)
spec.loader.exec_module(candidate)
root=candidate.SCRATCH
bankpath=next(p for p in [root/'cubic-incidence-mfs448.npz',
                          root/'.worktrees/radiation/cubic-incidence-mfs448.npz'] if p.exists())
bank=np.load(bankpath)
src,co,modes=(bank[k] for k in ('sources','coefficients','modes'))
spatial=2048
incidents=1024
alpha=2*np.pi*np.arange(incidents)/incidents
direction=np.exp(1j*alpha)
wall=candidate.m.frame(spatial)
frame=wall/abs(wall)
circle=np.exp(2j*np.pi*np.arange(spatial)/spatial)


def chord_min(points):
    amplitude=candidate.near_scatter(points,src,co)
    prev=None; first=None; low=np.full(incidents,np.inf)
    for j in range(0,spatial,128):
        spec=np.zeros((128,incidents),complex)
        spec[:,modes%incidents]=amplitude[j:j+128]
        total=np.exp(16j*np.real(points[j:j+128,None]*np.conj(direction)))-np.fft.fft(spec,axis=1)
        if first is None: first=total[0]
        if prev is not None: total=np.vstack((prev,total))
        prev=total[-1].copy()
        if j+128==spatial: total=np.vstack((total,first))
        d=np.diff(total,axis=0); a=total[:-1]
        t=np.clip(-np.real(a*np.conj(d))/np.maximum(abs(d)**2,1e-50),0,1)
        low=np.minimum(low,np.min(abs(a+t*d),axis=0))
    return low


def compare(label,series):
    lows=np.array([chord_min(z) for z in series])
    best=np.max(lows,axis=0); j=np.argmin(best)
    print(label,'single minima',*[f'{v:.5g}' for v in np.min(lows,axis=1)],
          'paired minimum',f'{best[j]:.5g}','angle',f'{alpha[j]:.6f}',
          'fraction either >1e-5',f'{np.mean(best>1e-5):.4f}',flush=True)


if __name__=='__main__':
    for j in range(1,10):
        fractions=(j/10-.008,j/10+.008)
        compare('inner '+str(j),[(1-t)*wall+2.7*t*frame for t in fractions])
    for r in [2.7,2.85,3,3.15,3.3,3.45,4.5,6.0]:
        compare('outer '+str(r),[(r+s)*circle for s in [-.012,.012]])
