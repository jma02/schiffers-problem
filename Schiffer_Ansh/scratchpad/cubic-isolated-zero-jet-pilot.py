"""Pilot for allowing isolated zeros on exterior barriers of the asymmetric cubic.

Enumerates incident angles only to test uniformity. Each field uses its own
one-illumination source column. The pointwise tabulation is exploratory.
"""
import importlib.util
import os
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("local_cubic_network",HERE/"cubic-oval-exterior-network.py")
model=importlib.util.module_from_spec(spec)
spec.loader.exec_module(model)
K=16


def metrics(u,ux,uy,xx,xy,yy):
    """Derivatives supplied in units k and k^2; output phase-invariant up to g selection."""
    size=abs(u)
    grad=np.sqrt(abs(ux)**2+abs(uy)**2)
    J=np.abs(np.imag(np.conj(ux)*uy))/np.maximum(grad,1e-18)
    B=np.zeros_like(size)
    for vx,vy in ((ux.real,uy.real),(ux.imag,uy.imag)):
        scale=np.maximum(np.hypot(vx,vy),1e-30)
        tx,ty=-vy/scale,vx/scale
        normal=-ty*ux+tx*uy
        hess=tx**2*xx+2*tx*ty*xy+ty**2*yy
        curv=np.abs(np.imag(np.conj(normal)*hess))/np.maximum(grad,1e-18)
        B=np.maximum(B,curv)
    return size,np.maximum(size,J),np.maximum(np.maximum(size,J),B)


def kernel_row(z,src):
    rel=z[:,None]-src
    r=abs(rel)
    nx,ny=rel.real/r,rel.imag/r
    x=K*r
    G=.25*(1j*model.bessel("j0",x)-model.bessel("y0",x))
    Gp=.25*(model.bessel("y1",x)-1j*model.bessel("j1",x))
    diff=-G-2*Gp/x
    return (G,nx*Gp,ny*Gp,Gp/x+nx**2*diff,nx*ny*diff,Gp/x+ny**2*diff)


def main():
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--angles",type=int,default=256)
    parser.add_argument("--points",type=int,default=512)
    parser.add_argument("--phase",type=float,default=0.)
    args=parser.parse_args()
    files=[HERE/"cubic-incidence-mfs448.npz",HERE/".worktrees/radiation/cubic-incidence-mfs448.npz"]
    bank=np.load(next(p for p in files if p.is_file()),allow_pickle=False)
    src,c,modes=[bank[x] for x in ("sources","coefficients","modes")]
    theta=2*np.pi*(np.arange(args.angles)+args.phase)/args.angles
    d=np.exp(1j*theta)
    strengths=c@np.exp(-1j*modes[:,None]*theta)
    unit=np.exp(2j*np.pi*(np.arange(args.points)+args.phase)/args.points)
    wall=model.curve.f(unit)
    kvec=(np.ones(d.shape),1j*d.real,1j*d.imag,-d.real**2,-d.real*d.imag,-d.imag**2)
    print("ring   min |U|   with first-jet   with second-jet   near-zero sample count (<.002)")
    for label,z in [(f"{v:.2f}",(1-v)*wall+v*2.7*wall/abs(wall)) for v in (.05,.10,.15,.25,.40,.65,1.)]+[(str(r),r*unit) for r in (3,4,5,9,15,25,45,60)]:
        plane=np.exp(1j*K*np.real(z[:,None]*np.conj(d)))
        # Each row can be applied to all independent incidence columns.
        jets=[plane*direction-G@strengths for G,direction in zip(kernel_row(z,src),kvec)]
        score=metrics(*jets)
        print(label,*(f"{x.min():.9g}" for x in score),np.sum(score[0]<.002),flush=True)


if __name__=="__main__":
    main()
