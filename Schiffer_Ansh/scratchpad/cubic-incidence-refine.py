"""Optional numerical correction of an already frozen modal trial, using its wall spectrum."""

from pathlib import Path
import runpy
import numpy as np

HERE=Path(__file__).resolve().parent
fit=runpy.run_path(str(HERE/"cubic-incidence-modal-fit.py"))
base=HERE/"cubic-incidence-mfs448.npz"
old=np.load(base)
cache=np.load(HERE/"cubic-incidence-mfs448-wall-spectrum.npz")
spec=cache["center"].T
n=len(spec)
training=1024
assert n%training==0
res=np.fft.ifft(spec,axis=0)[::n//training]*n
phi,_=fit["setup"](old["sources"],112,training)
fr=np.abs(np.fft.fftfreq(training,d=1/training))
weight=1+(fr/50)**2
A=np.fft.fft(phi,axis=0)*weight[:,None]
r=np.fft.fft(res,axis=0)*weight[:,None]
change,_,rank,_=np.linalg.lstsq(A,r,rcond=1e-13)
trial=old["coefficients"]+change
print("least-squares rank, old-to-new absolute coefficient change, total variation:",
      rank,abs(change).sum(),abs(trial).sum(),flush=True)
np.savez_compressed(HERE/"cubic-incidence-mfs448-refined.npz",sources=old["sources"],
                    modes=old["modes"],coefficients=trial)
