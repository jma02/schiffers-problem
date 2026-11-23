"""Find simultaneous (wall parameter, incident azimuth) zeros on fixed interpolating loops."""

import argparse
import os
from pathlib import Path
import runpy

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np


scratch=next(p for p in Path(__file__).resolve().parents if (p/"cubic-vortex-ring-search.py").is_file())
ring=runpy.run_path(str(scratch/"cubic-vortex-ring-search.py"))
source=scratch/"cubic-oval-angular-sensitivity.py"
if not source.exists(): source=scratch/".worktrees/audit"/source.name
local=runpy.run_path(str(source))
data=ring["bank"]()


def shape(eta,theta):
    z=np.exp(1j*theta)
    a,b,c=.32*np.exp(.22j)/z,.16*np.exp(.85j)/z**2,.045*np.exp(-.41j)/z**3
    f=2*z+a+b+c
    ft=1j*(2*z-a-2*b-3*c)
    n=f/abs(f)
    nt=(ft-n*np.real(ft*n.conj()))/abs(f)
    return (1-eta)*f+eta*2.7*n,(1-eta)*ft+eta*2.7*nt


def root_eval(eta,t,a):
    pos,tan=shape(eta,t)
    u,x,y,_,_,_,ua,_,_=(z.item() for z in ring["at"](pos,a,data))
    ut=16*(tan.real*x+tan.imag*y)
    return u,ut,ua


def roots(eta,n,m,error):
    theta=np.arange(n)*2*np.pi/n
    angle=np.arange(m)*2*np.pi/m
    pt,_=shape(eta,theta)
    modal=local["near_scatter"](pt,*data[:2])
    spec=np.zeros((n,m),complex)
    spec[:,data[2]%m]=modal
    f=np.exp(16j*np.real(pt[:,None]*np.exp(-1j*angle)))-np.fft.fft(spec,axis=1)
    corner=(f,np.roll(f,-1,0),np.roll(np.roll(f,-1,0),-1,1),np.roll(f,-1,1))
    phase=sum(np.angle(corner[(i+1)%4]*corner[i].conj()) for i in range(4))
    seeds=list(zip(*np.where(abs(phase)>4)))
    found=[]
    for a,b in seeds:
        x=(a+.5)*2*np.pi/n; y=(b+.5)*2*np.pi/m
        for _ in range(12):
            u,ut,ua=root_eval(eta,x,y)
            if abs(u)<2e-13: break
            jac=np.array([[ut.real,ua.real],[ut.imag,ua.imag]])
            step=np.linalg.solve(jac,[u.real,u.imag])
            x-=np.clip(step[0],-.015,.015); y-=np.clip(step[1],-.015,.015)
        if abs(u)>2e-10:continue
        x,y=x%(2*np.pi),y%(2*np.pi)
        if any(abs(np.exp(1j*(x-p))-1)+abs(np.exp(1j*(y-q))-1)<1e-6 for p,q,_,_ in found):continue
        det=abs(np.imag(ut.conjugate()*ua))
        found.append((x,y,abs(ut),error*abs(ut)/det))
    found.sort(key=lambda r:r[1])
    if not found:
        print("eta",eta,"no transverse roots detected",flush=True)
        return
    gaps=np.array([(found[(i+1)%len(found)][1]-r[1])%(2*np.pi) for i,r in enumerate(found)])
    scales=np.array([r[3] for r in found])
    margin=gaps-scales-np.roll(scales,-1)
    b=np.argmin(margin)
    print("eta",round(eta,7),"roots",len(found),"min da",f"{gaps.min():.7g}",
          "min |Utheta|",f"{min(r[2] for r in found):.6g}",
          "max native angular radius",f"{scales.max():.5g}",
          "closest linearized gap",f"{margin[b]:.6g}",
          "incidence pair",found[b][1],found[(b+1)%len(found)][1],flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--eta",type=float,nargs="+",default=[j/7 for j in range(1,8)])
    cli.add_argument("--grid",type=int,nargs=2,default=[1024,1024])
    cli.add_argument("--error",type=float,default=4.57e-9)
    args=cli.parse_args()
    for e in args.eta: roots(e,*args.grid,args.error)
