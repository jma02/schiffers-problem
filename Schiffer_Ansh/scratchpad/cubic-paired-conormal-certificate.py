"""Certify a nonzero wall conormal along a path from the mark to a rear ray."""
import importlib.util
import math
import os
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("paired",here/"cubic-paired-conormal-arcs.py")
pilot=importlib.util.module_from_spec(spec);spec.loader.exec_module(pilot)
n=pilot.n;v=n.v;arb=v.arb;acb=v.acb
count=4096

def mark_angle():
    aa,bb,cc=v.a
    def poly(z):return 2*z**4-aa*z*z-2*bb*z-3*cc
    def der(z):return 8*z**3-2*aa*z-2*bb
    r=acb(arb(".67425549"),arb(".07812340"))
    for _ in range(5):r=(r-poly(r)/der(r)).mid()
    rad=arb("1e-54")
    assert abs(poly(r))+rad**2*(abs(12*r**2-aa)+rad*abs(8*r)+2*rad**2)<rad*abs(der(r))
    r+=acb(arb(0,rad),arb(0,rad))
    u=r/abs(r);p=v.wall(u)
    assert abs(p.arg()-arb(".1311800181842441"))<arb("1e-14")
    return .1311800181842441

def sample(rows,z,u,tr,co,modes,tw):
    zz=z[rows,None];unit=u[rows,None]
    off=zz-tr.src
    x=16*np.sqrt(off.real**2+off.imag**2)
    addr=np.rint(16*x).astype(int);dt=x-addr/16;ix=addr-tr.first
    assert ix.min()>=0 and ix.max()<len(tr.table)
    der=np.zeros_like(x,complex)
    for k in range(tr.table.shape[1]-1,0,-1):der=der*dt+k*tr.table[ix,k]
    kernel=16*der*(off.real*unit.real+off.imag*unit.imag)/(x/16)
    ac=kernel@co
    spec=np.zeros((len(rows),count),complex);spec[:,modes%count]=ac
    sc=v.radix_transform(spec,tw,-1)
    phase=16*(zz.real*tw.real+zz.imag*tw.imag)
    return 16j*(unit.real*tw.real+unit.imag*tw.imag)*v.unit_exp(phase)-sc

def local_sup(a,num):
    h=np.maximum.reduce([np.roll(a,-j,axis=-1) for j in range(-5,7)])
    return np.maximum.reduce([h[j:j+num] for j in range(12)])

def main():
    mark=mark_angle()
    tr,co,modes=n.make_trial()
    roots=v.angular_nodes(count);walls,units=v.network_input(roots)
    z=np.array([v.midpoint(x,arb("2e-15")) for x in walls])
    u=np.array([v.midpoint(x,arb("1.3e-16")) for x in units])
    tw=np.array([v.midpoint(x,arb("1.3e-16")) for x in roots])
    sep=(np.angle(u)-mark)%(2*np.pi)
    half_a=(sep<np.pi+.004)|(sep>2*np.pi-.004)
    half_b=(sep>np.pi-.004)|(sep<.004)
    best=np.full((2,count),np.inf)
    leb,c1,factor=n.c.interpolation()
    # The Cauchy estimate includes factorial(12), unlike the spectral
    # moment estimate in the co-rotating far-region calculation.
    prod=factor*math.factorial(12)
    a=prod*arb("2e8")*(2*v.pi/(count*arb(".04")))**12
    b=prod*arb("1e12")*(2*v.pi/(count*arb(".15")))**12
    remainder=float((a+leb*b).upper())+1e-13
    node=1e-6;physical=3.197e-6
    for i in range(0,count,32):
        # central rows correspond to local indices 6..37.
        inds=np.arange(i-6,i+32+7)%count
        f=sample(inds,z,u,tr,co,modes,tw)
        a0=f[6:38];a1=f[7:39]
        a2=np.roll(a0,-1,axis=-1);a3=np.roll(a1,-1,axis=-1)
        mid=a0+a1+a2+a3;normal=np.conj(mid/np.maximum(abs(mid),1e-30))
        bilinear=np.minimum.reduce([np.real(y*normal) for y in (a0,a1,a2,a3)])
        # Both fields are needed on theta nodes i-5,...,i+32-1+6.
        gx=abs(f[2:]+f[:-2]-2*f[1:-1])
        gy=abs(np.roll(f[1:-1],1,axis=-1)+np.roll(f[1:-1],-1,axis=-1)-2*f[1:-1])
        hx=local_sup(gx,32);hy=local_sup(gy,32)
        err=c1*(np.maximum(hx,hy)+leb*np.minimum(hx,hy))
        lower=bilinear-err-remainder-physical-(1+4*c1*(1+leb))*node-1e-10
        for k,mask in enumerate((half_a,half_b)):
            best[k]=np.minimum(best[k],np.min(lower,axis=0,where=mask[i:i+32,None],initial=np.inf))
    front=np.real(tw*np.exp(-1j*mark))>=-.01
    use=np.where(front,np.maximum(best[0],best[1]),np.inf)
    idx=np.argmin(use)
    print("native smaller conormal on better semicircle",use[idx],"incident cell",idx,
          "spatial interpolation remainder",remainder,"left and right",best[:,idx],flush=True)
    assert use[idx]>.001

if __name__=="__main__":main()
