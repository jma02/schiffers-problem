"""Locate vortex lines of the physical column by winding in (azimuth,incidence)."""
import runpy
from pathlib import Path
import numpy as np
mod=runpy.run_path(str(Path(__file__).with_name("cubic-isolated-zero-fold-search.py")))
at,bank,equations=mod["at"],mod["bank"],mod["equations"]
K=16


def candidates(r,data,n=320,m=256):
    ang=2*np.pi*np.arange(n)/n
    inc=2*np.pi*np.arange(m)/m
    z=r*np.exp(1j*ang)
    u,*_=at(z,inc,data,False)
    a,b,c,d=u,np.roll(u,-1,0),np.roll(np.roll(u,-1,0),-1,1),np.roll(u,-1,1)
    winds=sum(np.angle(y*np.conj(x)) for x,y in ((a,b),(b,c),(c,d),(d,a)))/(2*np.pi)
    roots=[]
    for j,l in zip(*np.where(abs(winds)>.9)):
        theta=ang[j]+np.pi/n
        alpha=inc[l]+np.pi/m
        for _ in range(12):
            z=r*np.exp(1j*theta)
            uv,x,y,*_,ua,xa,ya=(a.item() for a in at(z,alpha,data))
            if abs(uv)<1e-11:break
            dr=K*(-z.imag*x+z.real*y)
            A=np.array([[dr.real,ua.real],[dr.imag,ua.imag]])
            try: ds=np.linalg.solve(A,[uv.real,uv.imag])
            except np.linalg.LinAlgError:break
            theta-=np.clip(ds[0],-.05,.05);alpha-=np.clip(ds[1],-.05,.05)
        if abs(uv)<1e-9:
            v=np.array([K*z.real,K*z.imag,alpha%(2*np.pi)])
            roots.append(v)
    return roots


def main():
    data=bank()
    hits=[]
    for r in (2.65,2.8,3.1,3.5,4.,5.,6.,8.,12.):
        roots=candidates(r,data)
        print("r",r,"fixed ring/angle zeros",len(roots),flush=True)
        ss=[]
        for v in roots:
            err,der,jets=equations(v,data)
            grad=np.linalg.norm(jets[1:3])
            ss.append((abs(err[-1])/(grad**2+1e-18),v,grad))
        if ss:
            s,v,g=min(ss,key=lambda t:t[0])
            print("first small angular rank",s,"physical x,y",v[:2]/16,"angle",v[2],"grad",g,flush=True)
        for _,v,_ in ss:
            v=v.copy()
            for _ in range(30):
                e,A,jets=equations(v,data)
                if max(abs(e))<1e-14:break
                try: dv=np.linalg.solve(A,-e)
                except np.linalg.LinAlgError: break
                dv*=min(1.,.1/max(abs(dv[2]),1e-10),1/max(abs(dv[0]),abs(dv[1]),1e-10))
                v+=dv
                if np.linalg.norm(v[:2])/K<2.55 or np.linalg.norm(v[:2])/K>16:break
            if np.max(abs(e))<1e-11 and np.linalg.norm(jets[1:3])>1e-4:
                v[2]%=2*np.pi
                if any(np.linalg.norm(v-w[1])<1e-3 for w in hits): continue
                rank=np.linalg.svd(A*np.array([1,1,.05]),compute_uv=False)[-1]
                hits.append((rank,v.copy()))
                print("fold",rank,*[v[0]/K,v[1]/K,v[2]],flush=True)
    print("folds",len(hits))


if __name__=="__main__":main()
