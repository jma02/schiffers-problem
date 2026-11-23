"""Explore constant energy-current multipliers at every sampled illumination."""
import importlib.util
import os
from pathlib import Path
import sys
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
here=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("g",here/"cubic-ghost-current-pilot.py")
g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
p=g.p

def main():
    n=int(sys.argv[1]) if len(sys.argv)>1 else 256
    alpha=2*np.pi*np.arange(n)/n
    d=np.exp(1j*alpha)
    wall=p.base.m.frame(n);unit=wall/abs(wall)
    c=p.coeff@np.exp(-1j*p.modes[:,None]*alpha)
    lo=np.full(n,-np.inf);hi=np.full(n,np.inf)
    tests=np.array([.02,.04,.06,.08,.1,.12,.14,.16,.18,.20,.25,.30,.35,.4,.5])
    margins=np.full((len(tests),n),np.inf)
    locations=np.zeros((len(tests),n),complex)
    def add(z,u,sp,sr,st):
        cr=np.real(u[:,None]*np.conj(d));ct=np.real(1j*u[:,None]*np.conj(d))
        inc=np.exp(16j*np.real(z[:,None]*np.conj(d)))
        U=inc-sp;ur=16j*cr*inc-sr;ut=16j*ct*inc-st
        ud=cr*ur+ct*ut
        J=np.imag(np.conj(U)*ud);grad=(abs(ur)**2+abs(ut)**2)/16;power=16*abs(U)**2
        E=grad-power;mass=grad+power
        mask=(cr>=0)&((abs(z[:,None])<2.70000001)|(abs(np.imag(z[:,None]*np.conj(d)))<2.10000001))
        with np.errstate(divide="ignore",invalid="ignore"):
            ratio=-J/E
        mx=np.max(ratio,where=(E>0)&mask,axis=0,initial=-np.inf)
        mn=np.min(ratio,where=(E<0)&mask,axis=0,initial=np.inf)
        lo[:]=np.maximum(lo,mx);hi[:]=np.minimum(hi,mn)
        for j,b in enumerate(tests):
            q=np.where(mask,(J+b*E)/mass,np.inf);v=np.min(q,axis=0);new=v<margins[j]
            ix=np.argmin(q,axis=0)
            margins[j]=np.minimum(margins[j],v)
            locations[j,new]=z[ix[new]]
    for j in range(101):
        # A fixed .006 physical collar may be removed by the radial inequality.
        start=abs(wall)+.006;rr=start+(2.7-start)*j/100
        z=rr*unit;off=z[:,None]-p.src;dist=abs(off);x=16*dist/g.dd-1
        i=x.astype(int);t=x-i;a=1-t;w0=a*a*(1+2*t);w1=t*t*(1+2*a)
        v0=t*a*a*g.dd;v1=-t*t*a*g.dd
        P=w0*g.h0[i]+w1*g.h0[i+1]-v0*g.h1[i]-v1*g.h1[i+1]
        hp0=g.h0[i]-g.h1[i]/g.xs[i];hp1=g.h0[i+1]-g.h1[i+1]/g.xs[i+1]
        R=-16*(w0*g.h1[i]+w1*g.h1[i+1]+v0*hp0+v1*hp1)
        e=off*np.conj(unit[:,None])/dist
        add(z,unit,P@c,(R*e.real)@c,(R*e.imag)@c)
    w=np.exp(2j*np.pi*np.arange(1024)/1024);m=np.arange(-100,101)
    bank=np.fft.fft(p.base.near_scatter(2.7*w,p.src,p.coeff),axis=0)[m%len(w)]/len(w)
    rs=np.arange(2.7,11,.04)
    hh=p.base.m.hankels(rs,101)
    for r,h in zip(rs,hh):
        rat=h[abs(m)]/hh[0,abs(m)]
        prev=h[abs(abs(m)-1)].copy();prev[m==0]*=-1
        dr=16*(prev-abs(m)/(16*r)*h[abs(m)])/hh[0,abs(m)]
        def grid(f):
            out=np.zeros((n,n),complex)
            out[(m%n)[:,None],(-p.modes%n)[None,:]]=bank*f[:,None]
            return np.fft.ifft2(out)*n*n
        add(r*d,d,grid(rat),grid(dr),grid(1j*m/r*rat))
    best=np.max(margins,axis=0);which=np.argmax(margins,axis=0)
    i=np.argmin(best)
    print("all angle sampled common b range",lo.max(),hi.min(),"infeasible angles",sum(lo>=hi))
    print("worst optimal normalized margin",best[i],"alpha",alpha[i],"b",tests[which[i]],"physical",locations[which[i],i])
    for j in np.argsort(best)[:8]:
        print("limiting",j,alpha[j],lo[j],hi[j],best[j],tests[which[j]],locations[which[j],j])
    np.savez(here/f"cubic-ghost-energy-survey-{n}.npz",angles=alpha,lo=lo,hi=hi,tests=tests,margins=margins,locations=locations)
if __name__=="__main__":main()
