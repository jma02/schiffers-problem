"""Certify at most one zero per physical incidence on a fixed native guard loop."""
import argparse
import hashlib
import math
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from pathlib import Path
import runpy
import numpy as np

here=Path(__file__).resolve().parent
access=runpy.run_path(str(here/"cubic-ghost-angular-access.py"))
v,arb,co=(access[key] for key in ("v","arb","co"))
first_axis=access["axis_surplus"]
localmax=access["localmax"]
tau=2*v.pi

def geometry(N,eta):
    nodes=v.angular_nodes(N)
    wall=[v.wall(n) for n in nodes]
    a,b,c=v.a
    zp=[v.ii*(2*n-a/n-2*b/n**2-3*c/n**3) for n in nodes]
    pos=[];tangent=[]
    for z,dz in zip(wall,zp):
        norm=z/abs(z)
        dn=(dz-norm*(norm.conjugate()*dz).real)/abs(z)
        pos.append(v.midpoint((1-eta)*z+arb("2.7")*eta*norm,arb("2e-15")))
        tangent.append(v.midpoint((1-eta)*dz+arb("2.7")*eta*dn,arb("3e-15")))
    return np.array(pos),np.array(tangent)

def constants(eta,nt,na,bank):
    # Strip a=.02 in the real wall parameter and a=.018 for its derivative.
    width=arb(".02")
    B=arb("2.32")*(width.exp()-1)+arb(".16")*((2*width).exp()-1)+arb(".045")*((3*width).exp()-1)
    displacement=(1-eta)*B+eta*arb("2.7")*2*B/(arb("1.5")-B)
    clearance=arb("1.5")*(arb(".1")+eta*(arb("2.7")/arb("2.525")-1))-arb("2e-12")
    assert clearance-displacement>arb(".025")
    # On a complex wall-parameter strip, the outgoing distance moves by
    # at most the characteristic displacement, on the branch positive on the real axis.
    kernel=(16*displacement).exp()*(2/(v.pi*16*(clearance-displacement))).sqrt()/4
    mass=sum(abs(v.from_dyadic(z)) for z in bank["coefficients"].flat)
    M=(16*displacement).exp()+kernel*mass
    product=math.prod((arb(i)+arb(1)/2)**2 for i in range(6))
    tval=M*product*(tau/(nt*width))**12
    tder=(M/arb(".002"))*product*(tau/(nt*arb(".018")))**12
    modes=bank["modes"]
    moment=sum(sum(abs(v.from_dyadic(z)) for z in row)*abs(int(l))**12
               for l,row in zip(modes,bank["coefficients"].T))
    bell=[arb(1)]
    for j in range(1,13):
        bell.append(sum(math.comb(j-1,h-1)*arb("43.2")*bell[j-h] for h in range(1,j+1)))
    # The plane t-derivative includes the factor i k X'·d. Taking its
    # alpha derivatives by Leibniz costs at most 16*5*Bell_12(44.2).
    bshift=[arb(1)]
    for j in range(1,13):
        bshift.append(sum(math.comb(j-1,h-1)*arb("44.2")*bshift[j-h] for h in range(1,j+1)))
    af=product/math.factorial(12)*(tau/na)**12
    aval=af*(bell[-1]+moment/4)
    ader=af*80*(bshift[-1]+moment/4)
    return float((tval+2*aval).upper())+1e-12,float((tder+2*ader).upper())+1e-10

def samples(z,dz,ids,table,coeff,nodes,roots,modes):
    pos=z[ids]; tang=dz[ids]
    diff=pos[:,None]-table.src
    dist=abs(diff)
    t=16*dist
    idx=np.rint(16*t).astype(int)
    shift=t-idx/16
    idx-=table.first
    assert np.min(idx)>=0 and np.max(idx)<len(table.table) and np.min(t)>2
    val=table.table[idx,-1]
    deriv=np.zeros_like(val)
    for j in range(table.table.shape[-1]-2,-1,-1):
        deriv=deriv*shift+val
        val=val*shift+table.table[idx,j]
    dt=16*(diff.conj()*tang[:,None]).real/dist
    outputs=[]
    for kernels in (val,deriv*dt):
        pairs=np.zeros((len(pos),len(nodes)),complex)
        pairs[:,(-modes)%len(nodes)]=kernels@coeff
        outputs.append(v.radix_transform(pairs,roots,1))
    plane=v.unit_exp(16*(pos[:,None]*nodes.conj()).real)
    return plane-outputs[0],16j*(tang[:,None]*nodes.conj()).real*plane-outputs[1]

def fields(chunks,ebase,eprime):
    weak=[]; lower=[]; upper=[]
    for f,fp in chunks:
        for j,w in enumerate((f,fp)):
            # The extended t-block has six surplus nodes at each end.
            err=localmax(first_axis(w,1),0,0,1)+2*localmax(first_axis(w,0),1,-5,6)
            corners=[np.roll(np.roll(w,-it,0),-ia,1)[6:-7] for it in (0,1) for ia in (0,1)]
            err=err[6:-7]+(ebase if j==0 else eprime)
            if j==0:
                mean=sum(corners)
                direction=mean.conj()/np.maximum(abs(mean),1e-100)
                projections=np.minimum.reduce([(q*direction).real for q in corners])
                weak.append(projections<=err)
            else:
                # Rectangular enclosures suffice for the derivative on the weak span.
                lower.append(np.minimum.reduce([q.real for q in corners])-err+
                             1j*(np.minimum.reduce([q.imag for q in corners])-err))
                upper.append(np.maximum.reduce([q.real for q in corners])+err+
                             1j*(np.maximum.reduce([q.imag for q in corners])+err))
    return np.concatenate(weak),np.concatenate(lower),np.concatenate(upper)

def check(numer,denom,nt,na,chunk=128):
    assert 0<numer<denom and nt>=2048 and nt%chunk==0
    assert na>=512 and na&(na-1)==0
    eta=arb(numer)/denom
    bpath=next(p for p in (here/"cubic-incidence-mfs448.npz",v.SCRATCH/"cubic-incidence-mfs448.npz",
                          v.SCRATCH/".worktrees/radiation/cubic-incidence-mfs448.npz") if p.is_file())
    assert hashlib.sha256(bpath.read_bytes()).hexdigest()=="72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
    bank=np.load(bpath); table=v.Trial()
    assert np.array_equal(bank["sources"],table.src)
    assert np.array_equal(bank["modes"],np.arange(-112,113))
    assert co.interpolation()[0]<2
    assert arb("1.5")*eta*(arb("2.7")/arb("2.525")-1)>arb(".01")
    et,ep=constants(eta,nt,na,bank)
    # Errors for nodal algebra, Everett surplus amplification, native residual.
    ebase=et+2.5e-8+4.57e-9
    eprime=ep+5e-6+5*3.197e-6
    print("eta, mesh, raw value and derivative guards",numer,denom,nt,na,ebase,eprime,flush=True)
    z,dz=geometry(nt,eta)
    roots=np.array([v.midpoint(x,arb("1.3e-16")) for x in v.angular_nodes(na)])
    def chunks():
        for k in range(0,nt,chunk):
            ids=np.arange(k-6,k+chunk+7)%nt
            yield samples(z,dz,ids,table,bank["coefficients"],roots,roots,bank["modes"])
    mask,lo,hi=fields(chunks(),ebase,eprime)
    remaining=[];minmargin=float("inf");npresent=0;widest=0
    for a in range(na):
        ids=np.flatnonzero(mask[:,a])
        if not len(ids):continue
        npresent+=1
        # Choose the shortest circular arc containing ALL possible zero cells.
        wrapped=np.r_[ids,ids[0]+nt]
        gap=np.argmax(np.diff(wrapped))
        first=wrapped[gap+1]%nt; last=wrapped[gap]%nt
        arc=np.arange(first,first+(last-first)%nt+1)%nt
        widest=max(widest,len(arc))
        l=lo[arc,a];h=hi[arc,a]
        mid=np.sum(l+h)
        mid=mid/max(abs(mid),1e-100)
        proj=np.minimum(l.real*mid.real,h.real*mid.real)+np.minimum(l.imag*mid.imag,h.imag*mid.imag)
        margin=float(np.min(proj))-1e-10
        minmargin=min(minmargin,margin)
        if margin<=0: remaining.append((a,len(arc),margin))
    print("potential incidence cells, widest angular span, minimum projection, unresolved",npresent,
          widest,minmargin,len(remaining),remaining[:8],flush=True)
    return not remaining

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--levels",nargs="+",type=int,default=[1,2,3,4,5])
    parser.add_argument("--denominator",type=int,default=6)
    parser.add_argument("--grid",nargs=2,type=int,default=[8192,1024])
    args=parser.parse_args()
    assert all(check(j,args.denominator,*args.grid) for j in args.levels)
