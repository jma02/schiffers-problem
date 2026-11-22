"""Arb/binary64 exterior nonzero-network check at exact dyadic incident angles.

Reuses the audited 16384-point kernel, radix and interpolation routines.
argv[1:3] optionally supplies the incident numerator and denominator in turns.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import hashlib
import importlib.util
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
BASE=next(p for p in (HERE,HERE.parent/"audit") if (p/"certify-cubic-exterior-network.py").exists())
spec=importlib.util.spec_from_file_location("cubic_verified",BASE/"certify-cubic-exterior-network.py")
v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v)
arb,acb=v.arb,v.acb
num=int(sys.argv[1]) if len(sys.argv)>1 else -13
den=int(sys.argv[2]) if len(sys.argv)>2 else 128
direction=(2*v.pi*v.ii*num/den).exp()
d=v.midpoint(direction,arb("1.3e-16"))
N=v.N
physical=4.57e-9
scale=1.0

def plane(z):
    return v.unit_exp(16*(z.real*d.real+z.imag*d.imag))

def trial_for_direction():
    global scale
    p=next(p for p in (v.SCRATCH/"cubic-incidence-mfs448.npz", HERE.parent/"radiation"/"cubic-incidence-mfs448.npz") if p.is_file())
    assert hashlib.sha256(p.read_bytes()).hexdigest()=="72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
    b=np.load(p); roots=[(2*v.pi*v.ii*j/den).exp() for j in range(den)]
    assert list(b["modes"])==list(range(-112,113))
    phase=[roots[(-num*int(m))%den] for m in b["modes"]]
    exact=[sum(v.from_dyadic(z)*u for z,u in zip(row,phase)) for row in b["coefficients"]]
    trial=v.Trial()
    assert np.array_equal(trial.src,b["sources"])
    trial.coeff=np.array([v.midpoint(z,arb('2e-14')) for z in exact])
    strength=sum(abs(z) for z in exact)
    assert strength<3300
    scale=1 if strength<1100 else (2 if strength<2200 else 3)
    print('angle in turns',num,den,'source sum',float(strength),flush=True)
    return trial


def strength_lower(total,scattered,r):
    direct=v.circle_lower(total,min(.06,8/(16*r)),12000*scale,1.5e-7*scale)
    # Compare the two tests per spatial cell, so a distant sector controlled
    # by outgoing amplitude need not resolve the fast direct-plane phase.
    nex=np.roll(total,-1)
    dv=nex-total
    t=np.clip(-np.real(total*np.conj(dv))/np.maximum(abs(dv)**2,1e-40),0,1)
    mid=total+t*dv
    frame=np.conj(mid/np.maximum(abs(mid),1e-30))
    low=np.minimum(np.real(total*frame),np.real(nex*frame))
    def local_rough(field):
        sec=abs(np.roll(field,1)+np.roll(field,-1)-2*field)
        return 1.856*np.maximum.reduce([np.roll(sec,j) for j in range(-4,4)])
    h=2*np.pi/N
    low-=local_rough(total)+3600*12000*scale*(h/min(.06,8/(16*r)))**10
    amp=1-np.maximum(abs(scattered),abs(np.roll(scattered,-1)))-local_rough(scattered)
    amp-=3600*1600*scale*(h/.06)**10
    enhanced=np.min(np.maximum(low,amp))-1.5e-6*scale-2e-12
    return max(direct,enhanced)-physical


def near(trial,nodes):
    walls,unit=v.network_input(nodes)
    bounds=[]; choices=[]
    for j in range(1,10):
        top=-np.inf; select=None
        offsets=(50,30,15,0,-8) if j==1 else (0,8,-8,12,-12)
        for shift in offsets:
            lam=arb(100*j+shift)/1000
            pts=np.array([v.midpoint((1-lam)*z+lam*arb('2.7')*u,arb('2e-15')) for z,u in zip(walls,unit)])
            us=trial.at(pts)+plane(pts)-v.unit_exp(16*pts.real)
            low=v.circle_lower(us,1/128,1100*scale,1.9e-10*scale)-physical
            if low>top: top,select=low,shift
            if top>2e-5: break
        print('inner',j,select,top,flush=True)
        bounds.append(top);choices.append(select)
    assert min(bounds)>0
    anchor=np.array([v.midpoint(arb('2.7')*u,arb('2e-15')) for u in nodes])
    return v.unit_exp(16*anchor.real)-trial.at(anchor),min(bounds),choices


def connector(trial,first_shift):
    # Test accessible inward and flank rays. Only a winner is used.
    for j in ((num*64//den+17)%64,(num*64//den+32)%64,(num*64//den-16)%64,17):
        z=v.wall((v.ii*2*v.pi*j/64).exp()); rr=abs(z); u=z/rr
        lam=arb(100+first_shift)/1000
        start=(1-lam)*rr+lam*arb('2.7'); step=arb(1)/256
        if not start-rr>5*step:continue
        nn=int(float((arb('112.08')-start)/step))+2
        pts=np.array([v.midpoint((start+i*step)*u,arb('3e-14')) for i in range(-4,nn+5)])
        us=trial.at(pts,connector=True)+plane(pts)-v.unit_exp(16*pts.real)
        a,b=us[4:-5],us[5:-4]
        c=.5*(abs(a+b)-abs(a-b)); sec=abs(np.diff(us,2))
        rough=np.maximum.reduce([sec[i:i+len(c)] for i in range(8)])
        bound=min(c-1.856*rough)-3600*650*scale*(float(step)/.06)**10-.0033*scale-physical
        print("ray",j,bound,flush=True)
        if bound>0:return bound
    raise AssertionError("no connector")


def far(sc,nodes):
    modes=np.arange(-320,321)
    roots=np.array([v.midpoint(z,arb('1.3e-16')) for z in nodes])
    a=v.radix_transform(sc,roots,-1)[modes%N]/N
    assert sum(abs(a))<12
    v.ctx.prec=1024
    anchor=v.hankel_sequence(16*arb('2.7'),320)
    worst=1; changed=[]
    for j in range(730):
        top=-1
        for sj in (0,10,-10,16,-16):
            if j==0 and sj<0:continue
            rr=arb(2700+150*j+sj)/1000; r=float(rr)
            hr=v.hankel_sequence(16*rr,320)
            ratio=np.array([v.midpoint(h/q,arb('1e-15')) for h,q in zip(hr,anchor)])
            fr=np.zeros(N,complex);fr[modes%N]=a*ratio[abs(modes)]
            if j==729: assert np.sum(abs(fr))+1.6e-7*scale<.99
            scattered=v.radix_transform(fr,roots,1)
            total=plane(r*roots)-scattered
            bound=strength_lower(total,scattered,r)
            if bound>top: top,shift=bound,sj
            if top>2e-5:break
        if shift:changed.append((j,shift))
        if top<worst:
            worst=top
            if top<5e-5:print("circle",j,shift,top,flush=True)
        assert top>0,(j,top)
    return worst,changed


if __name__=="__main__":
    trial=trial_for_direction();nodes=v.angular_nodes(N)
    sc,bound,choices=near(trial,nodes)
    ray=connector(trial,choices[0])
    circles,changed=far(sc,nodes)
    print("complete",str(direction),bound,ray,circles,choices,changed,flush=True)
