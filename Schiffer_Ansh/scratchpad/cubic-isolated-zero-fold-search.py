"""Search for isolated tangencies of complex spatial zeros in the fixed-k cubic.

The three-variable search varies incidence only to find an example. Output
is a proposal for the separate interval certificate.
"""
import importlib.util
import os
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("jet_pilot",HERE/"cubic-isolated-zero-jet-pilot.py")
pilot=importlib.util.module_from_spec(spec)
spec.loader.exec_module(pilot)
K=16


def bank():
    candidates=[HERE/"cubic-incidence-mfs448.npz",HERE/".worktrees/radiation/cubic-incidence-mfs448.npz"]
    b=np.load(next(p for p in candidates if p.is_file()),allow_pickle=False)
    return tuple(b[x] for x in ("sources","coefficients","modes"))


def at(z,theta,data,angle_derivative=True):
    src,c,m=data
    theta=np.atleast_1d(theta)
    z=np.atleast_1d(z)
    d=np.exp(1j*theta)
    wave=np.exp(1j*K*np.real(z[:,None]*np.conj(d)))
    af=np.exp(-1j*m[:,None]*theta)
    coeff=c@af
    G=pilot.kernel_row(z,src)
    free=(np.ones_like(d),1j*d.real,1j*d.imag,-d.real**2,-d.real*d.imag,-d.imag**2)
    main=tuple(wave*s-g@coeff for s,g in zip(free,G))
    if not angle_derivative:
        return main
    wave_a=1j*K*np.imag(z[:,None]*np.conj(d))*wave
    coeff_a=c@((-1j*m[:,None])*af)
    angular=(wave_a,1j*d.real*wave_a-1j*d.imag*wave,1j*d.imag*wave_a+1j*d.real*wave)
    return main+tuple(a-g@coeff_a for a,g in zip(angular,G[:3]))


def equations(v,data):
    z=(v[0]+1j*v[1])/K
    u,x,y,xx,xy,yy,ua,xa,ya=[a.item() for a in at(z,v[2],data)]
    J=lambda t,s:np.imag(np.conj(t)*s)
    grad=np.array([x,y,ua])
    A=np.array([grad.real,grad.imag,
                [J(xx,y)+J(x,xy),J(xy,y)+J(x,yy),J(xa,y)+J(x,ya)]])
    return np.array([u.real,u.imag,J(x,y)]),A,(u,x,y,xx,xy,yy)


def main():
    data=bank()
    theta=np.arange(96)*2*np.pi/96
    angles=np.arange(192)*2*np.pi/192
    seeds=[]
    for r in (2.8,3.2,4,5):
        z=r*np.exp(1j*angles)
        u,x,y,*_=at(z,theta,data,False)
        grad=np.sqrt(abs(x)**2+abs(y)**2)
        score=(abs(u)/np.maximum(grad,.05)
               +abs(np.imag(x.conj()*y))/np.maximum(grad,.05)**2)
        score[grad<.04]=1e3
        ids=np.argsort(score.ravel())[:45]
        for i,j in zip(*np.unravel_index(ids,score.shape)):
            seeds.append([K*z[i].real,K*z[i].imag,theta[j]])
    hits=[]
    for seed in seeds:
        v=np.array(seed)
        for j in range(20):
            e,A,jets=equations(v,data)
            if max(abs(e))<1e-11:
                break
            try: dv=np.linalg.solve(A,-e)
            except np.linalg.LinAlgError: break
            dv*=min(1,1/np.maximum(abs(dv),[1,1,.10]).max()) if max(abs(dv[:2]))>1 else 1
            dv[2]=np.clip(dv[2],-.15,.15)
            v+=dv
            if not 2.65<np.hypot(*v[:2])/K<9: break
        if max(abs(e))<1e-11 and np.linalg.norm(A[0,:2])+np.linalg.norm(A[1,:2])>.15:
            v[2]%=2*np.pi
            if any(np.linalg.norm(v-p[1])<.001 for p in hits):continue
            spec=np.linalg.svd(A*np.array([1,1,.05]),compute_uv=False)
            jet=pilot.metrics(*(np.asarray(t) for t in jets))[-1]
            hits.append((spec[-1],v.copy(),jet,spec))
    print("distinct regular roots of the three equations",len(hits))
    for rank,v,score,spec in sorted(hits,key=lambda p:-p[0])[:8]:
        print("x y incidence",v[0]/K,v[1]/K,v[2],"second jet",score,"singular values",spec)
        print("residual",equations(v,data)[0])


if __name__=="__main__":
    main()
