"""Explore angular stability of the certified exterior barriers. Values are floating point."""
import importlib.util
import json
import math
import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

HERE=Path(__file__).resolve().parent
SCRATCH=next(p for p in (HERE,*HERE.parents) if (p/"gaussian-beam-nested-ovals.py").exists())
spec=importlib.util.spec_from_file_location("network",HERE/"cubic-oval-exterior-network.py")
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
SCALE=.01
P=5


def exp_coeffs(points,alpha):
    x=points.real*np.cos(alpha)+points.imag*np.sin(alpha)
    y=-points.real*np.sin(alpha)+points.imag*np.cos(alpha)
    terms=[None]+[1j*16*(y if j%2 else x)*(-1)**((j-1)//2 if j%2 else j//2)
                  *SCALE**j/math.factorial(j) for j in range(1,P+1)]
    co=[np.exp(1j*16*x)]
    for j in range(1,P+1):
        co.append(sum(l*terms[l]*co[j-l] for l in range(1,j+1))/j)
    return np.stack(co,axis=-1)


def mfs_fixed(alpha=0):
    data=json.loads((SCRATCH/"soft-cubic-mfs448-trial.json").read_text())
    def pair(label):
        return np.array([complex(float.fromhex(x),float.fromhex(y)) for x,y in data[label]])
    src=pair("sources")
    wall=m.frame(896)
    mat=m.kernel(16*abs(wall[:,None]-src))
    coefficients=np.linalg.lstsq(mat,exp_coeffs(wall,alpha),rcond=1.5e-14)[0]
    if alpha==0: coefficients[:,0]=pair("coefficients")
    zw=m.frame(1792,.37)
    err=exp_coeffs(zw,alpha)-m.kernel(16*abs(zw[:,None]-src))@coefficients
    return src,coefficients,np.max(abs(err),axis=0)


def near_scatter(points,src,coeff):
    upper=int(16000*(np.max(abs(points))+np.max(abs(src))))+4
    tab=np.arange(1,upper)*.001
    val=m.kernel(tab); der=.25e-3*(-1j*m.bessel("j1",tab)+m.bessel("y1",tab))
    z=points.ravel()
    out=np.empty((len(z),len(coeff[0])),complex)
    for i in range(0,len(z),128):
        zz=z[i:i+128]
        x=16*abs(zz[:,None]-src)/.001-1
        j=x.astype(int); u=x-j; v=1-u
        phi=v*v*(1+2*u)*val[j]+u*u*(1+2*v)*val[j+1]+u*v*v*der[j]-u*u*v*der[j+1]
        out[i:i+len(zz)]=phi@coeff
    return out.reshape(points.shape+(len(coeff[0]),))


def first_loss(points,full,scat,tests=(1e-5,3e-5,1e-4,3e-4,1e-3,3e-3)):
    # Two independent single-point bounds: total variation, or scattered amplitude.
    v0,s0=abs(full[...,0]),abs(scat[...,0])
    ratio=v0*SCALE/np.maximum(abs(full[...,1]),1e-20)
    idx=np.unravel_index(np.argmin(ratio),ratio.shape)
    print('critical linearized ratio',ratio[idx], 'point',points[idx], 'base',v0[idx])
    for dt in tests:
        w=(dt/SCALE)**np.arange(1,P+1)
        z=np.maximum(v0-abs(full[...,1:])@w,1-s0-abs(scat[...,1:])@w)
        i=np.unravel_index(np.argmin(z),z.shape)
        print(f' half-angle {dt:g} margin {z[i]:.7g} at {points[i]:.5g}')
    return ratio[idx]


def main(alpha=0):
    src,coef,err=mfs_fixed(alpha)
    print('incidence',alpha,'fitted coefficient l1',np.sum(abs(coef),axis=0),'sample residuals',err,flush=True)
    n=4096
    wall=m.frame(n); u=wall/abs(wall)
    s=np.arange(1,11)[:,None]/10
    pts=(1-s)*wall+s*2.7*u
    sc=near_scatter(pts,src,coef)
    print('inner rings');first_loss(pts,exp_coeffs(pts,alpha)-sc,sc)
    nodes=np.exp(2j*np.pi*np.arange(n)/n)
    sc=near_scatter(2.7*nodes,src,coef)
    modes=np.arange(-120,121)
    anc=np.fft.fft(sc,axis=0)[modes%n]/n
    rh=np.arange(2.7,71.26,.15)
    hn=m.hankels(rh,120)
    hn/=hn[:1].copy()
    for lo,hi in [(2.7,6),(6,20),(20,71.3)]:
        print('outer circle band',lo,hi)
        rr=rh[(rh>=lo)&(rh<hi)]
        rows=[]
        for r in rr:
            h=hn[np.argmin(abs(rh-r)),abs(modes),None]*anc
            spec=np.zeros((n,P+1),complex);spec[modes%n]=h
            z=np.fft.ifft(spec,axis=0)*n
            f=exp_coeffs(r*nodes,alpha)-z
            b0=abs(f[:,0]);s0=abs(z[:,0]); low=[]
            for da in (1e-5,3e-5,1e-4,3e-4,1e-3,3e-3):
                w=(da/SCALE)**np.arange(1,P+1)
                low.append(np.min(np.maximum(b0-abs(f[:,1:])@w,1-s0-abs(z[:,1:])@w)))
            rows.append(low)
        print('worst Taylor margins',np.min(rows,axis=0),flush=True)


def collisions():
    src,coef,_=mfs_fixed(0)
    n=4096; idx=np.arange(n)
    theta=2*np.pi*idx/n
    wall=m.frame(n); direction=wall/abs(wall)
    fins=np.arange(1,11)[:,None]/10
    near=(1-fins)*wall+fins*2.7*direction
    nodes=np.exp(1j*theta)
    rr=2.7+.15*np.arange(11)
    pts=np.vstack((near,rr[:,None]*nodes))
    vals=exp_coeffs(pts,0)-near_scatter(pts,src,coef)
    modes=np.arange(-180,181)
    for j,arr in enumerate(vals):
        spec=np.fft.fft(arr,axis=0)[modes%n]/n
        starts=[]
        for beta in np.linspace(-.7,.7,15):
            v=abs(arr@(beta**np.arange(P+1)))
            vv=(v<np.roll(v,-1))&(v<np.roll(v,1))&(v<.005)
            starts.extend((theta[p],beta) for p in np.flatnonzero(vv))
        found=[]
        for a,beta in starts:
            for _ in range(12):
                if abs(beta)>1:break
                e=np.exp(1j*modes*a); c=e@spec; dv=(1j*modes*e)@spec
                beta_p=beta**np.arange(P+1)
                f=c@beta_p; da=dv@beta_p; db=(np.arange(1,P+1)*c[1:])@beta_p[:-1]
                mat=np.array([[da.real,db.real],[da.imag,db.imag]])
                if abs(np.linalg.det(mat))<1e-14:break
                x,y=np.linalg.solve(mat,[f.real,f.imag]);a-=x;beta-=y
                if abs(x)+abs(y)<1e-10:
                    if abs(beta)<.8 and not any(abs(beta-p[1])<1e-6 for p in found):
                        found.append((a%(2*np.pi),beta,float(np.linalg.det(mat))))
                    break
        if found:
            print(('inner '+str(j+1)) if j<10 else ('r=%.2f'%rr[j-10]),
                  sorted([(round(a,7),round(beta*SCALE,9),round(det/SCALE,7)) for a,beta,det in found],key=lambda q:abs(q[1])),flush=True)


if __name__=="__main__":
    if '--collisions' in sys.argv: collisions()
    elif '--scan-loops' in sys.argv:
        import runpy
        d=runpy.run_path(str(HERE/'certify-cubic-exterior-directions.py'))
        src,c,_=mfs_fixed()
        z=np.exp(2j*np.pi*np.arange(16384)/16384)
        modes=np.arange(-120,121); h0=m.hankels([2.7],120)[0]
        anchor=np.fft.fft(near_scatter(2.7*z,src,c),axis=0)[modes%16384]/16384
        tmp=np.zeros((16384,6),complex)
        for r in [2.7,2.85,2.90,2.93,2.95,2.96,2.97,2.98,2.99,3.,3.01,3.02,3.03,3.035,3.04,3.05,3.06,3.075,3.10,3.15,3.30]:
            tmp[modes%16384]=anchor*(m.hankels([r],120)[0]/h0)[abs(modes),None]
            sc=np.fft.ifft(tmp,axis=0)*16384
            f=d['phases'](r*z)-sc
            basic=d['continuous'](f,.06,14500,8e-8,sc,d['plane_remainder'](r))
            print(r,basic,d['subbands'](f,sc,r) if basic<0 else basic,flush=True)
    else: main(float(sys.argv[1]) if len(sys.argv)>1 else 0)
