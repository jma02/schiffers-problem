"""Exploratory layout for separating near-wall cells throughout plane incidence."""
from pathlib import Path
import json
import numpy as np
from trilobe_rayleigh_trial import hankel


def trial(nrays=48,ns=120,nd=720):
    t=.12;N=108;M=38;n=np.arange(N+1);m=np.arange(M+1);d=np.arange(nd)*(2*np.pi/nd)
    src=json.loads(Path(__file__).with_name('trilobe-incidence-coeffs.json').read_text());co=[np.vectorize(float.fromhex)(src[f+'_re'])+1j*np.vectorize(float.fromhex)(src[f+'_im']) for f in ['cos','sin']]
    den=hankel(np.array([8.]),N)[0]; good=[]
    mxr=mxd=0.
    for j in range(nrays):
        th=2*np.pi*j/nrays;r0=1+t*np.cos(3*th);r=r0+(1.45-r0)*(1-np.cos(np.arange(ns+1)*np.pi/ns))/2;hh=hankel(8*r,N+1);h=r-r0
        gam=hh[:,:-1].copy();gam[1:]=(gam[1:]-gam[0])/h[1:,None];gam[0]=n*hh[0,:-1]/r0-8*hh[0,1:];gam*=.88**n/den
        cs=np.cos(th-d);Ip=np.exp(8j*r[:,None]*cs);Ip[1:]=(Ip[1:]-Ip[0])/h[1:,None];Ip[0]=8j*cs*Ip[0]
        U=Ip + (gam*np.cos(n*th))@co[0]@np.cos(m[:,None]*d)+(gam*np.sin(n*th))@co[1]@np.sin(m[:,None]*d)
        good.append(np.min(abs(U),axis=0))
        ur=np.pad(U,((1,1),(0,0)),mode='reflect');mxr=max(mxr,np.max(abs(ur[2:]-2*ur[1:-1]+ur[:-2]))/(np.pi/ns)**2);mxd=max(mxd,np.max(abs(np.roll(U,1,axis=1)-2*U+np.roll(U,-1,axis=1)))/(2*np.pi/nd)**2)
    good=np.array(good); print('min',good.min(),'second quotient',mxr,mxd);
    for threshold in [.001,.003,.005,.01,.015,.025,.04]:
        gaps=[]
        for ix in range(nd):
            rays=np.nonzero(good[:,ix]>threshold)[0];gaps.append(np.diff(np.r_[rays,rays[0]+nrays]).max())
        print(threshold,max(gaps),'area at worst', (1.45**2-.88**2)*np.pi/nrays*max(gaps))

if __name__=='__main__':trial()
