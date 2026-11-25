"""Single-wave nonzero path tests uniform on selectable incidence intervals."""
import importlib.util
import math
import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
here=Path(__file__).resolve().parent
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m

s=module("selected",here/"cubic-exterior-selected-columns.py")
v=s.v; arb=s.arb
delta=arb(sys.argv[3] if len(sys.argv)>3 else "1e-5")
degree=int(sys.argv[4]) if len(sys.argv)>4 else 2
assert degree in (2,5,7)
assert 0<delta and delta<arb("0.003001")
dt=float(delta)
M=s.N

def planes(z):
    x=z.real*s.d.real+z.imag*s.d.imag
    y=z.imag*s.d.real-z.real*s.d.imag
    a=v.unit_exp(16*x)
    if degree==2:return np.vstack((a,16j*dt*y*a,dt**2*(-16j*x-256*y*y)*a/2))
    coordinates=(x,y,-x,-y)
    terms=[None]+[16j*dt**j/math.factorial(j)*coordinates[j%4] for j in range(1,degree+1)]
    out=[a]
    for j in range(1,degree+1):
        out.append(sum(l*terms[l]*out[j-l] for l in range(1,j+1))/j)
    return np.array(out)

def plane_tail(radius,transverse=None):
    x=16*radius
    y=x if transverse is None else 16*np.minimum(radius,np.abs(transverse)+radius*(dt+2*np.pi/M)+1e-11)
    bell=[1]
    for j in range(degree+1):
        bell.append(sum(math.comb(j,l)*(y if l%2==0 else x)*bell[j-l] for l in range(j+1)))
    return bell[-1]*dt**(degree+1)/math.factorial(degree+1)*(1+1e-12)

def prepare():
    trial=s.trial_for_direction()
    p=next(p for p in (v.SCRATCH/"cubic-incidence-mfs448.npz",here.parent/"radiation"/"cubic-incidence-mfs448.npz") if p.is_file())
    b=np.load(p); modes=b["modes"]
    phase=[(2*v.pi*v.ii*((-s.num*int(m))%s.den)/s.den).exp() for m in modes]
    phases=[phase]
    for j in range(1,degree+1):
        phases.append([z*(-v.ii*int(m)*delta)/j for z,m in zip(phases[-1],modes)])
    c=[trial.coeff.copy()]+[[] for _ in range(degree)]; norms=[]
    for ph,out in zip(phases,c):
        bound=arb(0)
        for row in b["coefficients"]:
            w=sum(v.from_dyadic(z)*a for z,a in zip(row,ph))
            if isinstance(out,list):out.append(v.midpoint(w,arb("2e-14")))
            bound+=abs(w)
        norms.append(bound)
    assert sum(norms)<1100*s.scale
    weights=[(int(abs(m))*delta)**(degree+1)/math.factorial(degree+1) for m in modes]
    rem=sum(w*sum(abs(v.from_dyadic(z)) for z in col)
            for w,col in zip(weights,b["coefficients"].T))
    # On these real paths the point-source kernel has modulus <.25.
    err=float(rem)*.25*(1+1e-12)
    return trial,np.asarray(c),err

def field(trial,coef,z,connector=False):
    incident=planes(z)
    native=v.unit_exp(16*z.real)
    out=[]
    for row in coef:
        trial.coeff=row
        out.append(native-trial.at(z,connector=connector))
    return incident-np.array(out),np.array(out)

def rough(f):
    sec=np.sum(abs(np.roll(f,1,axis=-1)+np.roll(f,-1,axis=-1)-2*f),axis=0)
    return 1.856*np.maximum.reduce([np.roll(sec,j) for j in range(-4,4)])

def projected(f):
    nex=np.roll(f,-1,axis=-1)
    a=f[0];dv=nex[0]-a
    t=np.clip(-np.real(a*np.conj(dv))/np.maximum(abs(dv)**2,1e-40),0,1)
    mid=a+t*dv; n=np.conj(mid/np.maximum(abs(mid),1e-30))
    left,right=np.real(f*n),np.real(nex*n)
    low=np.minimum(left[0],right[0])-rough(f)
    for j in range(1,degree+1):
        loss=np.maximum(abs(left[j]),abs(right[j])) if j%2 else np.maximum(0,-np.minimum(left[j],right[j]))
        low-=loss
    return low

def near(trial,cs,nodes,error):
    walls,unit=v.network_input(nodes); worst=1;choices=[]
    for j in range(1,10):
        top=-1
        for sh in ((50,30,15,0,-8) if j==1 else (0,8,-8,12,-12)):
            lam=arb(100*j+sh)/1000
            pts=np.array([v.midpoint((1-lam)*z+lam*arb("2.7")*u,arb("2e-15")) for z,u in zip(walls,unit)])
            f,_=field(trial,cs,pts)
            low=min(projected(f))-3600*1200*s.scale*(2*np.pi/M*128)**10
            low-=s.physical+error+plane_tail(2.7)+(2.1e-9 if degree==2 else 2.9e-9)*s.scale+2e-12
            if low>top:top,select=low,sh
            if top>2e-5:break
        print("inner",j,select,top,flush=True)
        assert top>0
        choices.append(select);worst=min(top,worst)
    anchors=np.array([v.midpoint(arb("2.7")*u,arb("2e-15")) for u in nodes])
    _,out=field(trial,cs,anchors)
    return out,worst,choices

def connector(trial,cs,first,error):
    for j in ((s.num*64//s.den+17)%64,(s.num*64//s.den+32)%64,(s.num*64//s.den-16)%64,17):
        z=v.wall((v.ii*2*v.pi*j/64).exp()); rr=abs(z);u=z/rr
        lam=arb(100+first)/1000;start=(1-lam)*rr+lam*arb('2.7');step=arb(1)/256
        if not start-rr>5*step:continue
        nn=int(float((arb('112.08')-start)/step))+2
        pts=np.array([v.midpoint((start+i*step)*u,arb('3e-14')) for i in range(-4,nn+5)])
        f,_=field(trial,cs,pts,True)
        # Remove the padding, so projected's periodic edge never enters a tested stencil.
        low=min(projected(f)[4:-5])-3600*700*s.scale*(float(step)/.06)**10
        low-=.0036*s.scale+s.physical+error+plane_tail(112.2)
        print("connector",j,low,flush=True)
        if low>0:return low
    raise AssertionError("no connector")

def far(out,nodes,error):
    modes=np.arange(-320,321)
    roots=np.array([v.midpoint(z,arb('1.3e-16')) for z in nodes])
    a=v.radix_transform(out,roots,-1)[:,modes%M]/M
    assert np.sum(abs(a))<12
    v.ctx.prec=1024
    anchor=v.hankel_sequence(16*arb('2.7'),320)
    worst=1;changed=[]
    for j in range(730):
        top=-1
        for sh in (0,10,-10,16,-16):
            if j==0 and sh<0:continue
            rr=arb(2700+150*j+sh)/1000;r=float(rr)
            h=v.hankel_sequence(16*rr,320)
            ratio=np.array([v.midpoint(q/g,arb('1e-15')) for q,g in zip(h,anchor)])
            fr=np.zeros((degree+1,M),complex);fr[:,modes%M]=a*ratio[abs(modes)]
            node=(1.8e-7 if degree==2 else 2.5e-7)*s.scale
            if j==729:assert np.sum(abs(fr))+node+s.physical+error<.99
            sc=v.radix_transform(fr,roots,1);f=planes(r*roots)-sc
            h=2*np.pi/M
            strip=min(.06,8/(16*r))
            analytic=max(13000*s.scale,6000*s.scale+np.exp(16*r*(np.sinh(strip)+np.cosh(strip)*np.expm1(dt))))
            direct=projected(f)-3600*analytic*(h/strip)**10-plane_tail(r,np.imag(r*roots*np.conj(s.d)))
            amp=np.sum(abs(sc),axis=0)
            pure=1-np.maximum(amp,np.roll(amp,-1))-rough(sc)-3600*1800*s.scale*(h/.06)**10
            low=min(np.maximum(direct,pure))-10*node-2e-12-s.physical-error
            if low>top:top,sel=low,sh
            if top>2e-5:break
        if sel:changed.append((j,sel))
        assert top>0,(j,top)
        worst=min(worst,top)
    return worst,changed

if __name__=="__main__":
    t,c,e=prepare();print("delta",dt,"source Taylor remainder",e,flush=True)
    nodes=v.angular_nodes(M)
    out,inn,choices=near(t,c,nodes,e)
    ray=connector(t,c,choices[0],e)
    circ,shifts=far(out,nodes,e)
    print("COMPLETE",s.num,s.den,dt,inn,ray,circ,choices,shifts,flush=True)
