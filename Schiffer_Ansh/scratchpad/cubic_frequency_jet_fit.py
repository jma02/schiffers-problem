"""Construct first-order frequency corrections to the physical and ray trials."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
from pathlib import Path
import hashlib
import numpy as np
import sys
from cubic_all_angles_inward_sweep import m,reflected


def run(file):
    bank=np.load(file);src=bank["sources"];coeff=bank["coefficients"];modes=bank["modes"]
    outer,_=m.geometry(16)
    z=outer.frame(m.directions(2*len(src)))[0]
    r=abs(z[:,None]-src)
    ker=.25*(1j*m.bessel_real("j0",16*r)-m.bessel_real("y0",16*r))
    der=-.25*r*(1j*m.bessel_real("j1",16*r)-m.bessel_real("y1",16*r))
    dirs=np.exp(2j*np.pi*np.arange(512)/512)
    dot=np.real(z[:,None]*dirs.conj())
    inc=np.fft.ifft(1j*dot*np.exp(16j*dot),axis=1)[:,modes%512]
    dcoeff=np.linalg.lstsq(ker,inc-der@coeff,rcond=1.5e-14)[0]
    a,b,c=outer.harmonics
    root=max(np.roots([2,0,-a,-2*b,-3*c]),key=abs)
    def calc(h):
        return reflected(outer,src,coeff+h*dcoeff,modes,root,degree=48,modal=True,all_axes=True,k=16+h)
    h=.00025
    dr=(8*(calc(h/2)-calc(-h/2))-(calc(h)-calc(-h)))/(6*h)
    print("coefficient sums, maxima, per-field jet sums",np.sum(abs(dcoeff)),np.max(abs(dcoeff)),
          np.sum(np.abs(dr),axis=(1,2)))
    np.savez_compressed(Path(__file__).with_name("cubic_frequency_jet.npz"),sources_k=dcoeff,ray_k=dr,
                        base_sha256=hashlib.sha256(file.read_bytes()).hexdigest())


if __name__=="__main__":
    run(Path(sys.argv[1]))
