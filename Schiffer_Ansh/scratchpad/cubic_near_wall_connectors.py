"""Certify four alternative straight connectors joining the near-wall loops to r=2.7."""

import hashlib
import math
import os
from pathlib import Path
import runpy

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

scratch=next(p for p in Path(__file__).resolve().parents if (p/"certify-cubic-exterior-network.py").exists())
v=runpy.run_path(str(scratch/"certify-cubic-exterior-network.py"))
arb,acb,ii,pi=(v[name] for name in ("arb","acb","ii","pi"))
trial=v["Trial"]()
path=next(p for p in (scratch/"cubic-incidence-mfs448.npz",
                      scratch/".worktrees/radiation/cubic-incidence-mfs448.npz") if p.exists())
assert hashlib.sha256(path.read_bytes()).hexdigest()=="72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
bank=np.load(path)
src,c,modes=(bank[x] for x in ("sources","coefficients","modes"))
assert np.array_equal(src,trial.src) and np.array_equal(modes,np.arange(-112,113))
mass=sum(abs(v["from_dyadic"](z)) for z in c.flat)
assert mass < 11417
nr,na=512,2048
angle_nodes=v["angular_nodes"](na)
roots=np.array([v["midpoint"](q,arb("1.3e-16")) for q in angle_nodes])
native_error=4e-6


def one_ray(w):
    wall=v["wall"](w)
    direction=wall/abs(wall)
    length=arb("2.7")-abs(wall)
    r0=abs(wall)+length/7
    assert 0<length<arb("1.21")
    clearance=arb(10)
    for s in src:
        shifted=v["from_dyadic"](s)*direction.conjugate()
        along=arb(0).max(r0-shifted.real).max(shifted.real-arb("2.7"))
        clearance=clearance.min((shifted.imag**2+along**2).sqrt())
    assert 16*clearance>arb("2.01")
    arg=16*clearance
    H=lambda m: abs(acb(arg.bessel_j(m),arg.bessel_y(m)))
    # Four directional derivatives using the two polar Hankel ladder operators.
    constant=sum(math.comb(4,j)*H(abs(4-2*j)) for j in range(5))/16
    fourth=(16*length)**4*(1+mass*constant/4)
    pts=[direction*(r0+(arb("2.7")-r0)*i/nr) for i in range(nr+1)]
    z=np.array([v["midpoint"](q,arb("2e-15")) for q in pts])
    xx=16*np.sqrt((z.real[:,None]-src.real)**2+(z.imag[:,None]-src.imag)**2)
    ix=np.rint(16*xx).astype(int)
    assert ix.min()>=trial.first and ix.max()<trial.first+len(trial.table)
    delta=xx-ix/16
    ix-=trial.first
    phi=trial.table[ix,-1]
    for j in range(trial.table.shape[1]-2,-1,-1):
        phi=phi*delta+trial.table[ix,j]
    modal=phi@c
    spectral_second=np.sum(abs(modal)*modes[None,:]**2,axis=1).max()+.01
    second=(16*2.7)**2+16*2.7+spectral_second
    coeff=np.zeros((len(z),na),complex)
    coeff[:,modes%na]=modal
    scat=v["radix_transform"](coeff,roots,-1)
    field=v["unit_exp"](16*np.real(z[:,None]*np.conj(roots)))-scat
    ed2=np.max(abs(field[:-2]+field[2:]-2*field[1:-1]),axis=0)
    ed2=np.maximum(ed2,np.roll(ed2,-1))
    base=(field[:-1]+field[1:])
    norm=base+np.roll(base,-1,axis=1)
    rot=np.conj(norm)/np.maximum(abs(norm),1e-100)
    floor=np.minimum.reduce([np.real(y*rot) for y in
            (field[:-1],field[1:],np.roll(field[:-1],-1,axis=1),np.roll(field[1:],-1,axis=1))]).min(axis=0)
    loss=float(fourth*(arb(6)/(7*nr))**4/24)+2*second*(2*np.pi/na)**2/8+1e-7
    return floor-.30*ed2-loss-native_error


if __name__=="__main__":
    wall_grid=v["angular_nodes"](4096)
    lower=arb("1.603")
    assert all(abs(v["wall"](w))>lower+arb("2.775")*pi/4096 for w in wall_grid)
    width=(arb("2.7")-lower)/6
    spectral=(pi/width)**2/(1+width/lower)
    assert spectral>264
    print("native radial floor",lower,"six-layer energy lower bound",spectral)
    result=np.stack([one_ray(w) for w in (acb(1),ii,acb(-1),-ii)])
    optimal=result.max(axis=0)
    print("4 native rays, incidence cells",na,"minimum",float(optimal.min()),
          "directions used",np.bincount(result.argmax(axis=0),minlength=4))
    assert optimal.min()>.1
