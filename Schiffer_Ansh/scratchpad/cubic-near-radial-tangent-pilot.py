"""Locate possible radial-tangent bearings between the wall and r=2.7."""
import argparse
import importlib.util
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("cert",HERE/"cubic-radial-tangent-certificate.py")
cert=importlib.util.module_from_spec(spec)
spec.loader.exec_module(cert)
v=cert.v


def evaluate(z,u,src,co,trial,count):
    fields=[]
    for first in range(0,len(z),64):
        sl=slice(first,first+64)
        vec=z[sl,None]-src
        r=abs(vec)
        target=16*r
        center=np.rint(16*target).astype(int)
        shift=target-center/16
        idx=center-trial.first
        assert idx.min()>=0 and idx.max()<len(trial.table)
        poly=trial.table[idx,-1]
        derivative=np.zeros_like(poly)
        for i in range(trial.table.shape[1]-2,-1,-1):
            derivative=derivative*shift+poly
            poly=poly*shift+trial.table[idx,i]
        derivative*=16*np.real(vec*np.conj(u[sl,None]))/r
        p=np.stack((poly@co,derivative@co),axis=1)
        spectrum=np.zeros((len(p),2,count),complex)
        spectrum[:,:,cert.co.INC%count]=p
        fields.append(np.fft.fft(spectrum,axis=2))
    return np.concatenate(fields)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--walls",type=int,default=768)
    parser.add_argument("--angles",type=int,default=512)
    parser.add_argument("--depths",type=int,default=48)
    args=parser.parse_args()
    trial=v.Trial()
    bank=next(p for p in (v.SCRATCH/"cubic-incidence-mfs448.npz",HERE.parent/"radiation"/"cubic-incidence-mfs448.npz") if p.is_file())
    data=np.load(bank); co=data["coefficients"]
    wall,_=v.network_input(v.angular_nodes(args.walls))
    wall=np.array([complex(float(z.real),float(z.imag)) for z in wall])
    u=wall/abs(wall)
    d=np.exp(2j*np.pi*np.arange(args.angles)/args.angles)
    cosine=np.real(u[:,None]*d.conj())
    gap=2.7-abs(wall)
    wall_phase=np.exp(16j*np.real(wall[:,None]*d.conj()))
    scores=[]
    totalmin=np.full_like(cosine,np.inf)
    for j in range(args.depths):
        eta=(1-np.cos(np.pi*j/(args.depths-1)))/2
        z=wall+eta*gap*u
        p=evaluate(z,u,trial.src,co,trial,args.angles)
        phase=np.exp(16j*np.real(z[:,None]*d.conj()))
        field=phase-p[:,0]
        radial=16j*cosine*p[:,0]-p[:,1]
        if j==0:
            base=field.copy()
            divided=gap[:,None]*(16j*cosine*wall_phase-p[:,1])
        else:
            divided=(field-base)/eta
        score=np.maximum(abs(divided),.5*abs(radial))
        score[cosine<0]=np.inf
        totalmin=np.minimum(totalmin,score)
        iw,ia=np.unravel_index(np.argmin(score),score.shape)
        scores.append((score[iw,ia],eta,2*np.pi*iw/args.walls,2*np.pi*ia/args.angles))
    for h0,h1 in [(0,.0001),(.0001,.02),(.02,.1),(.1,.25),(.25,.5),(.5,1.001)]:
        print("eta band, min score on nodes",h0,h1,min(s for s in scores if h0<=s[1]<h1),flush=True)
    possible=np.argwhere(totalmin<.0001)
    print("node pairs with min_eta score <.0001",len(possible),[(i/args.walls,j/args.angles,totalmin[i,j]) for i,j in possible[:30]],flush=True)
    np.set_printoptions(precision=6,suppress=True)
    for threshold in [.0003,.001,.003]:
        unresolved=totalmin<threshold
        extent=np.zeros(args.angles)
        for j in np.where(unresolved.any(axis=0))[0]:
            relative=np.angle(u[unresolved[:,j]]/d[j])
            extent[j]=np.ptp(relative)
        print("score",threshold,"possible incidence nodes",sum(unresolved.any(axis=0)),
              "largest bearing range",max(extent),"azimuth",2*np.pi*np.argmax(extent)/args.angles,flush=True)


if __name__=="__main__":
    main()
