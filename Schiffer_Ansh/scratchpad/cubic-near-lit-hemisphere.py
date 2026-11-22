"""Tensor check for the illuminated part of the physical near exterior."""
import hashlib
import importlib.util
import itertools
import math
import os
from pathlib import Path
import sys
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("sector",here/"cubic-corotating-sectors-certificate.py")
c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)
v=c.v;arb=v.arb
pilot="--pilot" in sys.argv
nt,na,nb=(512,512,96) if pilot else (4096,1024,640)
angles=(85,88,90,92,95,105,120)

def make_trial():
    p=next(q for q in (v.SCRATCH/"cubic-incidence-mfs448.npz",here.parent/"radiation"/"cubic-incidence-mfs448.npz") if q.is_file())
    assert hashlib.sha256(p.read_bytes()).hexdigest()=="72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
    dat=np.load(p);co=dat["coefficients"];modes=dat["modes"]
    tr=v.Trial();assert np.array_equal(tr.src,dat["sources"])
    return tr,co,modes

def sampled(tr,co,modes,wall,outer,target,eta,tw,base):
    S=np.empty((nt,na),complex)
    gap=eta<.001
    for j in range(0,nt,128):
        sl=slice(j,j+128);z=target[sl];z0=wall[sl];direction=outer[sl]-z0
        dx=z.real[:,None]-tr.src.real;dy=z.imag[:,None]-tr.src.imag
        dist=np.sqrt(dx*dx+dy*dy);x=16*dist
        if gap:
            a=z0.real[:,None]-tr.src.real;b=z0.imag[:,None]-tr.src.imag
            d0=np.sqrt(a*a+b*b);x0=16*d0
            centers=np.rint(16*x0).astype(int);u=x0-centers/16
        else:centers=np.rint(16*x).astype(int)
        dt=x-centers/16;ix=centers-tr.first
        assert ix.min()>=0 and ix.max()<len(tr.table)
        poly=tr.table[ix,-1]
        if gap:
            assert np.max(abs(dt))<.053
            deriv=np.zeros_like(poly)
            for k in range(tr.table.shape[-1]-2,-1,-1):
                deriv=deriv*dt+poly
                poly=poly*u+tr.table[ix,k]
            vx=direction.real[:,None];vy=direction.imag[:,None]
            slope=16*(2*(a*vx+b*vy)+eta*(vx*vx+vy*vy))/(d0+dist)
            kernel=deriv*slope
        else:
            for k in range(tr.table.shape[-1]-2,-1,-1):
                poly=poly*dt+tr.table[ix,k]
            kernel=poly
        response=kernel@co
        spectrum=np.zeros((len(z),na),complex);spectrum[:,modes%na]=response
        S[sl]=v.radix_transform(spectrum,tw,-1)
        if gap and base is None:
            response=poly@co
            spectrum[:,modes%na]=response
            if j==0:S0=np.empty_like(S)
            S0[sl]=v.radix_transform(spectrum,tw,-1)
    if base is None:base=S0
    if gap:
        assert np.max(abs(S))<50
        J=-2*np.real(S*np.conj(base))-eta*(S.real*S.real+S.imag*S.imag)
    else:
        assert np.max(abs(S))<2
        J=((base.real*base.real+base.imag*base.imag)-(S.real*S.real+S.imag*S.imag))/eta
    return base,J

def run():
    tr,co,modes=make_trial();nodes=v.angular_nodes(nt);awall,aunit=v.network_input(nodes)
    wall=np.array([v.midpoint(z,arb("2e-15")) for z in awall])
    aouter=[arb("2.7")*u for u in aunit]
    outer=np.array([v.midpoint(z,arb("2e-15")) for z in aouter])
    tw=np.array([v.midpoint(z,arb("1.3e-16")) for z in v.angular_nodes(na)])
    product=np.real((outer/2.7)[:,None]*np.conj(tw))
    angle_slack=(2.775/1.5)*(2*np.pi/nt)+2*np.pi/na+1e-10
    masks=[product<=np.cos(a*np.pi/180-angle_slack)+1e-12 for a in angles]
    peaks=np.full(len(masks),np.inf);d2=np.zeros(3);last=[];base=None
    for j in range(nb//2+1):
        ab=(1-(2*v.pi*j/nb).cos())/2
        target=np.array([v.midpoint(z+ab*(o-z),arb('2e-15')) for z,o in zip(awall,aouter)])
        base,J=sampled(tr,co,modes,wall,outer,target,float(ab),tw,base)
        for i,mask in enumerate(masks):peaks[i]=min(peaks[i],np.min(J,where=mask,initial=np.inf))
        for ix in (0,1):d2[ix]=max(d2[ix],np.max(abs(np.roll(J,1,axis=ix)+np.roll(J,-1,axis=ix)-2*J)))
        if len(last)>=2:d2[2]=max(d2[2],np.max(abs(J+last[0]-2*last[1])))
        if j==1 or j==nb//2:d2[2]=max(d2[2],2*np.max(abs(J-last[-1])))
        last.append(J)
        if len(last)>2:last.pop(0)
        if j%32==0:print("depth",j,"second diffs",d2,"rear node",peaks[2],flush=True)
    print("complete minima",peaks,"curvatures",d2,flush=True)
    if pilot:return
    # Trigonometric interpolation in theta, localized Fejer means in the other two coordinates.
    theta_leb=2+sum(1/(nt*(v.pi*min(j-1,nt-j)/nt).sin()) for j in range(2,nt))
    LB=np.array([float(theta_leb.upper())+1e-12,na/(na-2*224)+1e-12,nb/(nb-2*235)+1e-12])
    M=arb("1e13")
    eps_theta=4*M*(-arb(".02")*nt/2).exp()/(1-(-arb(".02")).exp())
    eps_b=(1+LB[2])*2*M*arb("1.2")**(-236)/(1-1/arb("1.2"))
    err=np.array([float(eps_theta.upper())+1e-13,0,float(eps_b.upper())+1e-13])
    def combined(vv):
        return min(vv[i]+LB[i]*vv[j]+LB[i]*LB[j]*vv[k] for i,j,k in itertools.permutations(range(3)))
    numeric=3e-5
    native=2e-5
    # The b-Fejer operator admits frequencies above the Nyquist index.
    # Apply the curvature inequality to the exact b-degree-235 truncation,
    # whose pointwise tail is eps_b/(1+LB[2]).
    tail=np.array([0,0,err[2]/(1+LB[2])])
    loss=combined(err)+combined(np.array([0,0,err[2]])+(np.pi**2/32)*LB*(d2+4*(numeric+tail)))
    print("continuous lower",peaks-numeric-loss-native,"loss",loss,"Lebesgue",LB,"analytic errors",err,flush=True)
    assert peaks[2]-numeric-loss-native>.12

if __name__=="__main__":run()
