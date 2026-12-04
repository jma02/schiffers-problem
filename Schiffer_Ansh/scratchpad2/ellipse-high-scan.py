"""Exploratory direction/phase screening at larger ellipse wavenumbers."""
from pathlib import Path
import importlib.util
import argparse
import numpy as np

loader = importlib.util.spec_from_file_location(
    "axial", Path(__file__).with_name("ellipse-flux-check.py"))
axial = importlib.util.module_from_spec(loader)
loader.loader.exec_module(axial)


def fields(k):
    directions=np.arange(65)*np.pi/128
    d=np.array([np.cos(directions),np.sin(directions)])
    sx,sy,_=axial.init(k)
    def grid(n):
        t=np.arange(n)*2*np.pi/n
        return np.array([np.cos(t),.5*np.sin(t)]).T
    p=grid(192)
    r=np.hypot(p[:,0,None]-sx,p[:,1,None]-sy)
    g=np.linalg.lstsq(.25j*axial.initial_hankel(k*r),
                      -np.exp(1j*k*(p@d)),rcond=1e-13)[0]
    p=grid(384)
    N=p*np.array([.5,2])
    x,y=p[:,0,None]-sx,p[:,1,None]-sy
    r=np.hypot(x,y)
    dz=1e-6
    hp=(axial.initial_hankel(k*r+dz)-axial.initial_hankel(k*r-dz))/(2*dz)
    q=1j*k*(N@d)*np.exp(1j*k*(p@d))+.25j*k*(hp*(N[:,0,None]*x+N[:,1,None]*y)/r)@g
    return q,np.max(np.sum(abs(g),axis=0))


def scan():
    parser=argparse.ArgumentParser()
    parser.add_argument("frequencies",type=float,nargs="*")
    parser.add_argument("--thresholds",type=float,nargs="+",default=[.05,.15,.35])
    args=parser.parse_args()
    freqs=args.frequencies or [8,8.25,8.5,8.75,9,9.25,9.5,9.75,10,10.5,
                                11,11.5,12,13,14]
    phases=np.exp(1j*np.pi*np.arange(64)/64)
    print("k  max-weight-l1 | threshold : all phases/all d, best phase/all d, best axial")
    for k in freqs:
        q,A=fields(k)
        line=[]
        for threshold in args.thresholds:
            counts=[]
            for z in q.T:
                cnt=[]
                for r in (z[:,None]*phases).real.T:
                    sign=np.sign(r[abs(r)>threshold])
                    cnt.append(sum(sign!=np.roll(sign,1)))
                counts.append([min(cnt),max(cnt)])
            counts=np.array(counts)
            line.append((threshold,*np.min(counts,axis=0).tolist(),int(counts[0,1])))
        print(k, round(A,1), line, flush=True)


if __name__=="__main__":
    scan()
