"""Refine undecided inner-cube cells by local sixth-order interpolation."""
import argparse
from fractions import Fraction
from functools import lru_cache
import math
import runpy
from pathlib import Path
import numpy as np

D=runpy.run_path(str(Path(__file__).with_name("trilobe-67-full-inner-cube.py")))
arb,pi,nt,ns,nd= [D[k] for k in ("arb","pi","nt","ns","nd")]
G,E,tiny=[D[k] for k in ("G","E","tiny")]
deg=[D[k] for k in ("ntcut","nscut","mcut")]
steps=[pi/nt,pi/ns,pi/nd]
bound=[1250,250,1250]
refine=8


def weights():
    W=[]
    indices=list(range(-2,4))
    for a in range(refine+1):
        t=Fraction(a,refine)
        w=[math.prod((t-i)/(n-i) for i in indices if i!=n) for n in indices]
        assert sum(abs(x) for x in w)<Fraction(3,2)
        W.append([float(x) for x in w])
    return np.array(W)


def corners(v):
    return np.stack([v[i:i+refine,j:j+refine,l:l+refine] for i in (0,1) for j in (0,1) for l in (0,1)],axis=-1).reshape(-1,8)


def coarse(u,v):
    def low(row,sg,l):
        z=sg*(row[0] if l==0 else row[1] if l==1 else row[0]+row[1] if l==2 else row[0]-row[1])
        z=np.minimum(z[:-1],z[1:])
        return np.minimum(z,np.roll(z,-1,axis=1))
    ans=np.full((ns,2*nd),-150*G,dtype="int64")
    for l in range(4):
        for s in (-1,1):
            b=np.minimum(low(u,s,l),low(v,s,l))
            if l>=2:b=7*b//10
            ans=np.maximum(ans,b)
    return ans


def verify(start,stop):
    dt=D["tails"]();trigs=D["trigs"]();W=weights()
    loss=[sum((arb(5)/24 if a==b else arb(1)/8)*(steps[b]*deg[b])**2 for b in range(3)) for a in range(3)]
    C=[(m+4*tiny/h**2)/(1-l) for m,h,l in zip(bound,steps,loss)]
    linear=sum(h*h*c/8 for h,c in zip(steps,C))
    remainder=[arb(225)/64/720*h**6*N**4*c for h,N,c in zip(steps,deg,C)]
    # Order s, theta, direction, in the elementary telescoping bound.
    fine=remainder[1]+arb(3)/2*remainder[0]+arb(9)/4*remainder[2]+arb(27)/8*(2*E+tiny)+linear/refine**2+2*tiny
    native=arb(462)/10**6
    coarse_cut=float((linear+2*E+2*tiny+native+arb(1)/10**6).upper())
    fine_cut=float((fine+native+arb(1)/10**6).upper())
    print("coarse cutoff",coarse_cut,"fine cutoff",fine_cut,"sixth order error",list(map(float,remainder)),flush=True)
    phases=[]
    for i in range(32):
        a=Fraction(i,32);q=(1-a*a)/(1+a*a);s=2*a/(1+a*a)
        for x,y in [(q,s),(-s,q),(-q,-s),(s,-q)]: phases.append((float(x),float(y)))
    @lru_cache(maxsize=10)
    def get(j):
        return D["theta_slice"](j,trigs,dt)
    refl=(-np.arange(2*nd))%(2*nd)
    @lru_cache(maxsize=10)
    def view(j):
        if j<0:return get(-j)[:,:,refl]
        # The dyadic least-squares coefficients are not exactly threefold
        # covariant. Use actual unreduced angles for the interpolation stencil.
        return get(j)
    total=0;best=100.;worst=100.
    for j in range(start,stop):
        co=coarse(view(j),view(j+1))
        wk=np.argwhere(co<=math.ceil(coarse_cut*G))
        total+=len(wk)
        for s,d in wk:
            si=np.abs((np.arange(s-2,s+4)+ns)%(2*ns)-ns)
            di=np.arange(d-2,d+4)%(2*nd)
            Z=np.stack([view(j+off)[:,si[:,None],di] for off in range(-2,4)])
            assert np.max(np.abs(Z))<100*G
            xv=(Z[:,0]+1j*Z[:,1])/G
            # All data entries are exact binary fixed point. Each complex
            # coordinate passes through three real six-entry dot products.
            v=np.einsum("ai,bj,ck,ijk->abc",W,W,W,xv,optimize=True)
            z=corners(v); lo=np.full(z.shape[0],-1e3)
            # Retire each fine cell as soon as a strict half-plane passes.
            pending=np.arange(len(z))
            for x,y in phases:
                if len(pending)==0:break
                sub=z[pending]
                lo[pending]=np.maximum(lo[pending],np.min(x*sub.real+y*sub.imag,axis=1))
                pending=pending[lo[pending]<=fine_cut]
            b=float(lo.min());worst=min(worst,b)
            assert b>fine_cut,(j,s,d,b,fine_cut)
        if len(wk)<co.size:
            best=min(best,float(co[co>math.ceil(coarse_cut*G)].min())/G)
        if j%8==0 or j+1==stop:
            print("theta cell",j,"total refined",total,"coarse witness",best,"fine witness",worst,flush=True)
    print("PASS native margin",min(best-coarse_cut,worst-fine_cut),"total refined",total,flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--start",type=int,default=0)
    ap.add_argument("--stop",type=int,default=nt//3)
    a=ap.parse_args()
    verify(a.start,a.stop)
