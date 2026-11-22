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
    def __init__(self,count,table,fit=False):
        points=v.angular_nodes(count)
        wall,unit=v.network_input(points)
        self.wall=np.array([v.midpoint(z,arb("2e-15")) for z in wall])
        self.unit=np.array([v.midpoint(z,arb("1.3e-16")) for z in unit])
        self.gap=2.7-abs(self.wall)
        self.roots=np.array([v.midpoint(p,arb("1.3e-16")) for p in points])
        self.spatial=self.roots[(-np.arange(count)[:,None]*INC[None,:])%count]
        rel=np.array([float((u*p.conjugate()).arg()) for u,p in zip(unit,points)])
        self.inc_angle=v.unit_exp(rel[:,None]*INC[None,:])*(1j**(abs(INC)%4))
        if fit:
            # Preserve the original unvalidated fit. The independent checker
            # above uses interval-rounded roots and a principal relative angle.
            angle=np.array([float(2*v.pi*j/count) for j in range(count)])
            principal=np.array([float(u.arg()) for u in unit])
            self.spatial=v.unit_exp(-angle[:,None]*INC[None,:])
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
    obj=Native(nt,table,fit=True);m=np.arange(-degree,degree+1)
    sampled=np.empty((nd+1,len(m),len(INC)),complex)
    tail=0.
    for j in range(nd+1):
        eta=float((1-(v.pi*j/nd).cos())/2)
        row=np.fft.fft(obj.at(eta,False),axis=0)/nt
        mask=np.ones(nt,bool);mask[m%nt]=False
        tail=max(tail,np.sum(abs(row[mask])))
        sampled[j]=row[m%nt]
    d=np.fft.fft(np.concatenate((sampled,sampled[-2:0:-1])),axis=0)[:nd+1]/nd
    d[0]*=.5;d[-1]*=.5
    print("input angular truncation at sampled depths",tail,flush=True)
    for bound in (10,16,24,32,40,50,64,84,110):
        if bound<=nd: print("Chebyshev tail above",bound,np.sum(abs(d[bound+1:])),flush=True)
    print("complete mode sum",np.sum(abs(d)),flush=True)
    return d


def load_model(path, maxj=32):
    with np.load(path) as f:
        idx=f["index"];c=f["coefficients"];shape=tuple(f["shape"])
    keep=idx[:,0]<=maxj
    d=np.zeros((maxj+1,*shape[1:]),complex)
    d[tuple(idx[keep].T)]=c[keep]
    assert np.sum(abs(d))<1930
    return d


def continuum_transfer():
    k=arb(16);nt,nb=8192,640;mt,mb=2550,254
    width=arb(".02");beta=arb("1.2")
    bank=(k/4)*210*21*11417*(112*width).exp()
    polynomial=1930*max((110*width).exp(),beta**32,key=float)
    strip=arb(3)*10**9
    assert bank+polynomial+100000<strip
    lt=arb(nt)/(nt-2*mt);lb=arb(nb)/(nb-2*mb)
    tail_t=2*strip*(-width*(mt+1)).exp()/(1-(-width).exp())
    tail_b=2*strip*beta**(-mb-1)/(1-1/beta)
    err=lt*lb*arb("1.1e-7")+(1+lt)*tail_t+lt*(1+lb)*tail_b
    assert err<arb("1.43e-6")
    assert arb(2).sqrt()*(err+arb("1.2")*arb("3.197e-6"))<arb("8e-6")
    # First term of the positive majorant is order 112 on each tail.
    assert 40*arb("21.6")**112/math.factorial(112)/(1-arb("21.6")/113)<arb("1e-27")
    return float(err.upper())


def verify(path,start,end,nt=8192,nb=640):
    print("per-component uniform trial transfer",continuum_transfer(),flush=True)
    table=plane_table()
    native=Native(nt,table)
    assert np.sum(abs(native.co))<11417
    d=load_model(path);hs=np.arange(-(d.shape[1]//2),d.shape[1]//2+1)
    fs=np.zeros((len(INC),nt),complex)
    worst=0.
    for j in range(start,min(end,nb//2)+1):
        angle=2*v.pi*j/nb
        eta=float((1-angle.cos())/2)
        t=np.array([v.midpoint((p*angle).cos(),arb("1.3e-16")).real for p in range(len(d))])
        fs[:,hs%nt]=(t@d.reshape(len(d),-1)).reshape(d.shape[1:]).T
        model=v.radix_transform(fs,native.roots,1).T
        e=np.max(np.sum(abs(model-native.at(eta,True)),axis=1))
        worst=max(worst,e)
        assert e<1e-8,(j,e)
        if j%20==0:print("depth",j,"cumulative sample-error",worst,flush=True)
    print("VERIFIED",start,min(end,nb//2),"worst sample l1",worst,flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--walls",type=int,default=512)
    parser.add_argument("--depth-degree",type=int,default=72)
    parser.add_argument("--spatial-degree",type=int,default=110)
    parser.add_argument("--save",type=Path)
    parser.add_argument("--check",type=Path)
    parser.add_argument("--range",nargs=2,type=int,default=[0,320])
    args=parser.parse_args()
    if args.check:
        verify(args.check,*args.range)
        return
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
