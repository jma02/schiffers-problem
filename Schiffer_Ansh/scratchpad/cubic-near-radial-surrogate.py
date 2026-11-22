"""Construct the radial pressure derivative on the cubic's physical collar."""
import argparse
import hashlib
import importlib.util
import math
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("radial",HERE/"cubic-radial-tangent-certificate.py")
rad=importlib.util.module_from_spec(spec);spec.loader.exec_module(rad)
v=rad.v
arb=v.arb
INC=rad.co.INC


def plane_table():
    # J'_l has absolute real derivatives bounded by one at every order.
    # For negative orders here use the symmetric regular plane coefficient
    # i^|l| J_|l|.  The powers of the physical angular unit are signed.
    v.ctx.prec=768
    tab=np.empty((45*16-22*16+1,113,8))
    for j in range(22*16,45*16+1):
        x=arb(j)/16
        bes=[x.bessel_j(0),x.bessel_j(1)]
        for n in range(1,121): bes.append((2*n/x)*bes[-1]-bes[-2])
        for l in range(113):
            for q in range(8):
                n=q+1
                term=arb(0)
                for h in range(n+1):
                    m=l-n+2*h
                    sign=(-1)**(h+(abs(m) if m<0 else 0))
                    term+=sign*math.comb(n,h)*bes[abs(m)]
                tab[j-22*16,l,q]=v.midpoint(term/(2**n*math.factorial(q)),arb("1.3e-16")).real
    return tab


class Native:
    def __init__(self,count,table):
        points=v.angular_nodes(count)
        wall,unit=v.network_input(points)
        self.wall=np.array([v.midpoint(z,arb("2e-15")) for z in wall])
        self.unit=np.array([v.midpoint(z,arb("1.3e-16")) for z in unit])
        self.gap=2.7-abs(self.wall)
        angle=np.array([float(2*v.pi*j/count) for j in range(count)])
        principal=np.array([float(u.arg()) for u in unit])
        self.spatial= v.unit_exp(-angle[:,None]*INC[None,:])
        self.inc_angle=v.unit_exp((principal-angle)[:,None]*INC[None,:])*(1j**(abs(INC)%4))
        self.tr=v.Trial()
        bank=next(p for p in (v.SCRATCH/"cubic-incidence-mfs448.npz",HERE.parent/"radiation"/"cubic-incidence-mfs448.npz") if p.is_file())
        assert hashlib.sha256(bank.read_bytes()).hexdigest()=="72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
        self.data=np.load(bank)
        assert np.array_equal(self.data["sources"],self.tr.src)
        self.co=self.data["coefficients"];self.tab=table

    def at(self,eta,checked):
        z=self.wall+eta*self.gap*self.unit
        t=16*(abs(self.wall)+eta*self.gap)
        it=np.rint(16*t).astype(int)
        h=t-it/16
        jt=self.tab[it-22*16]
        j=jt[:,:,-1]
        for s in range(6,-1,-1):j=j*h[:,None]+jt[:,:,s]
        result=16*self.gap[:,None]*self.inc_angle*j[:,abs(INC)]
        for start in range(0,len(z),64):
            sl=slice(start,start+64)
            vec=z[sl,None]-self.tr.src
            dist=np.abs(vec)
            x=16*dist
            centers=np.rint(16*x).astype(int)
            off=x-centers/16;ix=centers-self.tr.first
            assert ix.min()>=0 and ix.max()<len(self.tr.table)
            der=np.zeros_like(vec)
            for q in range(self.tr.table.shape[1]-1,0,-1):der=der*off+q*self.tr.table[ix,q]
            g=16*self.gap[sl,None]*der*np.real(vec*self.unit[sl,None].conj())/dist
            if checked:
                parts=[g[:,j:j+16]@self.co[j:j+16] for j in range(0,len(self.co),16)]
                while len(parts)>1:
                    parts=[parts[j]+parts[j+1] if j+1<len(parts) else parts[j] for j in range(0,len(parts),2)]
                sc=parts[0]
            else:
                sc=g@self.co
            result[sl]-=self.spatial[sl]*sc
        return result


def coefficients(nt,nd,degree,table):
    obj=Native(nt,table);m=np.arange(-degree,degree+1)
    sampled=np.empty((nd+1,len(m),len(INC)),complex)
    tail=0.
    for j in range(nd+1):
        eta=float((1-(v.pi*j/nd).cos())/2)
        row=np.fft.fft(obj.at(eta,False),axis=0)/nt
        mask=np.ones(nt,bool);mask[m%nt]=False
        tail=max(tail,np.sum(abs(row[mask])))
        sampled[j]=row[m%nt]
    out=np.fft.rfft if False else np.fft.fft
    d=out(np.concatenate((sampled,sampled[-2:0:-1])),axis=0)[:nd+1]/nd
    d[0]*=.5;d[-1]*=.5
    print("input angular truncation at sampled depths",tail,flush=True)
    for bound in (10,16,24,32,40,50,64,84,110):
        if bound<=nd: print("Chebyshev tail above",bound,np.sum(abs(d[bound+1:])),flush=True)
    print("complete mode sum",np.sum(abs(d)),flush=True)
    return d


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--walls",type=int,default=512)
    parser.add_argument("--depth-degree",type=int,default=72)
    parser.add_argument("--spatial-degree",type=int,default=110)
    parser.add_argument("--save",type=Path)
    args=parser.parse_args()
    table=plane_table()
    d=coefficients(args.walls,args.depth_degree,args.spatial_degree,table)
    if args.save:
        # Keep exact dyadic coefficients with a negligible discarded L1 tail.
        budget=1e-10
        nz=abs(d)>budget/d.size
        ids=np.array(np.nonzero(nz)).T.astype(np.int16)
        vals=d[tuple(ids.T)]
        print("sparse",len(vals),"of",d.size,"dropped",np.sum(abs(d[~nz])),flush=True)
        np.savez_compressed(args.save,index=ids,coefficients=vals,shape=np.array(d.shape))


if __name__=="__main__":
    main()
