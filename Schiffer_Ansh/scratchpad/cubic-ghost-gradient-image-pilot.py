"""Sample the gradient-image necessary condition. This quadrature is exploratory."""
import argparse
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from pathlib import Path
import runpy
import numpy as np

here=Path(__file__).resolve().parent
scratch=next(p for p in here.parents if (p/"cubic-isolated-zero-fold-search.py").is_file())
jet=runpy.run_path(str(scratch/"cubic-isolated-zero-fold-search.py"))
src,bank,modes=jet["bank"]()
model=jet["pilot"].model
k=16

def run(nt,nr,ninc):
    angle=(np.arange(nt)+.5)*2*np.pi/nt
    phasor=np.exp(1j*angle)
    wall=model.frame(32768)
    sort=np.argsort(np.angle(wall))
    wallr=np.interp(angle,np.angle(wall[sort]),abs(wall[sort]),period=2*np.pi)
    # The physical nonzero certificate presently clears at least r>=7.
    R=7.
    radii=wallr[None,:]+(R-wallr[None,:])*(np.arange(nr)[:,None]+.5)/nr
    ws=(radii*(R-wallr[None,:])/nr*2*np.pi/nt).ravel()
    z=(radii*phasor).ravel()
    alpha=2*np.pi*np.arange(ninc)/ninc
    dirs=np.exp(1j*alpha)
    charges=bank @ np.exp(-1j*modes[:,None]*alpha)
    step=.001
    grid=np.arange(1,170000)*step
    g0=model.kernel(grid)
    g1=.25*(model.bessel("y1",grid)-1j*model.bessel("j1",grid))
    # Magnitude bins for the normalized logarithmic gradient, and its angle quadrants.
    bounds=np.array([0,.15,.35,.7,1.4,3,np.inf])
    prob=np.r_[bounds[:-1]**2/(1+bounds[:-1]**2),1.]
    quota=4*np.pi/k**2*np.diff(prob)/4
    # Channels are modulus and each sign of four scalar phase projections.
    tally=np.zeros((9,ninc,len(quota),4))
    coarse=np.zeros((3,ninc))
    for start in range(0,len(z),80):
        block=slice(start,min(start+80,len(z)))
        at=z[block]
        rel=at[:,None]-src
        rad=abs(rel)
        x,y=rel.real/rad,rel.imag/rad
        t=k*rad
        cell=t/step-1
        ix=cell.astype(int)
        frac=cell-ix
        g=(1-frac)*g0[ix]+frac*g0[ix+1]
        h=(1-frac)*g1[ix]+frac*g1[ix+1]
        q=-g-2*h/t
        co=at[:,None]*dirs.conj()
        inc=np.exp(1j*k*co.real)
        allowed=(abs(at[:,None])<2.7)|((co.real>0)&(abs(co.imag)<2.1))
        native=[inc-g@charges,1j*dirs.real*inc-(x*h)@charges,
                1j*dirs.imag*inc-(y*h)@charges,
                -dirs.real**2*inc-(h/t+x*x*q)@charges,
                -dirs.real*dirs.imag*inc-(x*y*q)@charges,
                -dirs.imag**2*inc-(h/t+y*y*q)@charges]
        channels=[native]
        for beta in np.arange(4)*np.pi/4:
            channels.append([np.real(u*np.exp(-1j*beta)) for u in native])
        for j,fields in enumerate(channels):
            u,ux,uy,xx,xy,yy=fields
            px,py=-ux/u,-uy/u
            hxx=(px*px-xx/u).real
            hxy=(px*py-xy/u).real
            hyy=(py*py-yy/u).real
            p=(px.real+1j*py.real)*dirs.conj()
            determinant=hxx*hyy-hxy**2
            density=np.where((hxx+hyy>0)&allowed,np.maximum(0,determinant),0)*4/(1+abs(p)**2)**2
            if j==0:
                keep=allowed&(p.real>0)&(abs(p)>.35)&(abs(p)<1.4)
                base=(1+abs(p)**2)
                trace=np.maximum(0,1-(px.imag**2+py.imag**2)/base)
                area=ws[block,None]*keep
                coarse[0]+=(area*trace**2).sum(axis=0)
                coarse[1]+=(area*(trace>0)).sum(axis=0)
                coarse[2]+=(area*(density>0)).sum(axis=0)
            bin_r=np.searchsorted(bounds,abs(p),side="right")-1
            bin_a=(np.floor(np.angle(p)*2/np.pi).astype(int))%4
            ai=np.broadcast_to(np.arange(ninc)[None,:],p.shape)
            channel=0*ai if j==0 else 2*j-1+(u<0).astype(int)
            np.add.at(tally,(channel,ai,bin_r,bin_a),density*ws[block,None])
    ratio=tally/quota[None,None,:,None]
    for a in range(ninc):
        # The restricted table uses only moderate slopes to reduce grid underresolution.
        subset=ratio[:,a,1:4,:]
        ch,ir,ia=np.unravel_index(np.argmin(subset),subset.shape)
        common=tally[0,a,2:4,:][:,[0,3]].sum()/(2*quota[2:4].sum())
        upper=coarse[:,a]/(2*quota[2:4].sum())
        print(f"{alpha[a]:.6f}  {tally[0,a].sum()/quota.sum()/4:.4g}  "
              f"{common:.4g}  {subset.min():.4g}  {ch:d} {ir+1:d} {ia:d} "
              + " ".join(f"{v:.4g}" for v in upper),flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--grid",nargs=3,type=int,default=(240,125,16))
    run(*parser.parse_args().grid)
