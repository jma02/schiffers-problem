"""Confine all possible conormal zeros of each native incidence to one short arc."""
import math
from pathlib import Path
import runpy
import numpy as np

here=Path(__file__).resolve().parent
loop=runpy.run_path(str(here/"cubic-guard-loop-angular-access.py"))
v,arb=loop["v"],loop["arb"]

def run(nt=8192,na=1024,chunk=128):
    bpath=next(p for p in (here/"cubic-incidence-mfs448.npz",v.SCRATCH/"cubic-incidence-mfs448.npz",
                          v.SCRATCH/".worktrees/radiation/cubic-incidence-mfs448.npz") if p.is_file())
    assert loop["hashlib"].sha256(bpath.read_bytes()).hexdigest()=="72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
    bank=np.load(bpath); table=v.Trial()
    assert np.array_equal(bank["sources"],table.src) and np.array_equal(bank["modes"],np.arange(-112,113))
    assert loop["co"].interpolation()[0]<2
    width=arb(".02")
    B=arb("2.32")*(width.exp()-1)+arb(".16")*((2*width).exp()-1)+arb(".045")*((3*width).exp()-1)
    b=B+width*(1+2*B/(arb("1.5")-B))
    clear=arb(".15")-arb("2e-12")-b
    mass=sum(abs(v.from_dyadic(x)) for x in bank["coefficients"].flat)
    M=(16*b).exp()*(1+mass*(2/(v.pi*16*clear)).sqrt()/4)/width
    prod=math.prod((arb(i)+arb(1)/2)**2 for i in range(6))
    et=M*prod*(2*v.pi/(nt*width))**12
    moment=sum(sum(abs(v.from_dyadic(x)) for x in row)*abs(int(l))**12
               for l,row in zip(bank["modes"],bank["coefficients"].T))
    bell=[arb(1)]
    for j in range(1,13): bell.append(sum(math.comb(j-1,h-1)*arb("44.2")*bell[j-h] for h in range(1,j+1)))
    ea=prod/math.factorial(12)*(2*v.pi/na)**12*16*(bell[-1]+moment/4)
    guard=float((et+2*ea).upper())+3.197e-6+1.2e-6
    angles=v.angular_nodes(nt)
    wall=[v.wall(u) for u in angles]
    z=np.array([v.midpoint(u,arb("2e-15")) for u in wall])
    n=np.array([v.midpoint(u/abs(u),arb("3e-16")) for u in wall])
    roots=np.array([v.midpoint(u,arb("1.3e-16")) for u in v.angular_nodes(na)])
    masks=[]
    for t in range(0,nt,chunk):
        ids=np.arange(t-6,t+chunk+7)%nt
        _,q=loop["samples"](z,n,ids,table,bank["coefficients"],roots,roots,bank["modes"])
        err=loop["localmax"](loop["first_axis"](q,1),0,0,1)+2*loop["localmax"](loop["first_axis"](q,0),1,-5,6)
        corners=[np.roll(np.roll(q,-i,0),-j,1)[6:-7] for i in (0,1) for j in (0,1)]
        av=sum(corners);direction=av.conj()/np.maximum(abs(av),1e-100)
        masks.append(np.minimum.reduce([(q*direction).real for q in corners])<=err[6:-7]+guard)
    mask=np.concatenate(masks)
    widest=0
    # Certified critical-ray angular location lies in [0.11,0.12].
    anchor=np.arange(math.floor(.11*nt/(2*np.pi)),math.ceil(.12*nt/(2*np.pi))+1)
    overlap=0;separation=nt
    for a in range(na):
        ids=np.flatnonzero(mask[:,a])
        if not len(ids):continue
        wrap=np.r_[ids,ids[0]+nt]
        gap=np.argmax(np.diff(wrap))
        start=wrap[gap+1]%nt;end=wrap[gap]%nt
        arc=np.arange(start,start+(end-start)%nt+1)%nt
        widest=max(widest,len(arc))
        delta=abs(arc[:,None]-anchor[None,:])
        sep=np.minimum(delta,nt-delta).min()
        separation=min(separation,sep)
        overlap+=int(sep==0)
    print("node/physical/interpolation guard, affected incidence slices, largest consecutive cells, angular width",
          guard,np.any(mask,axis=0).sum(),widest,widest*2*np.pi/nt)
    print("marked-critical-ray overlap, least cell separation",overlap,separation)
    assert widest*2*np.pi/nt < .008437 and separation >= 67
    assert np.any(mask,axis=0).sum() <= 376

if __name__=="__main__":run()
