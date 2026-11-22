"""Verify all-angle nonzero exterior sectors from the cubic's modal bank.

Evaluates a tensor grid in relative receiver angle, incidence, and inverse
radius. The proof of the continuous enclosure is in cubic-exterior-modal-sectors.md.
"""
import hashlib
import importlib.util
import math
import os
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

HERE=Path(__file__).resolve().parent
BASE=next(p for p in (HERE,HERE.parent/"audit") if (p/"certify-cubic-exterior-network.py").exists())
spec=importlib.util.spec_from_file_location("verified",BASE/"certify-cubic-exterior-network.py")
v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v)
arb,acb=v.arb,v.acb
M=512
NR=512
ORDER=12
START=5
LAST=NR+6
SPATIAL=np.arange(-100,101)
INC=np.arange(-112,113)
SECTORS=[(60,2.7),(45,3.5),(30,4.5),(20,6),(15,8),(10,10),(5,20),(0,65)]

def extract():
    bank=next(p for p in (v.SCRATCH/"cubic-incidence-mfs448.npz",HERE.parent/"radiation"/"cubic-incidence-mfs448.npz") if p.is_file())
    assert hashlib.sha256(bank.read_bytes()).hexdigest()=="72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39"
    data=np.load(bank)
    src,co=data["sources"],data["coefficients"]
    trial=v.Trial()
    assert np.array_equal(src,trial.src) and np.array_equal(data["modes"],INC)
    assert sum(abs(v.from_dyadic(z)) for z in co.flat)<11417
    count=2048
    phases=v.angular_nodes(count)
    zz=np.array([v.midpoint(arb("2.7")*u,arb("2e-15")) for u in phases])
    tw=np.array([v.midpoint(u,arb("1.3e-16")) for u in phases])
    sample=np.empty((count,len(INC)),complex)
    for j in range(0,count,16):
        z=zz[j:j+16]
        dx=z.real[:,None]-src.real;dy=z.imag[:,None]-src.imag
        x=16*np.sqrt(dx*dx+dy*dy)
        i=np.rint(16*x).astype(int);h=x-i/16
        ix=i-trial.first
        assert ix.min()>=0 and ix.max()<len(trial.table)
        phi=trial.table[ix,-1]
        for k in range(trial.table.shape[-1]-2,-1,-1):
            phi=phi*h+trial.table[ix,k]
        terms=phi[:,:,None]*co[None,:,:]
        while terms.shape[1]>1:
            if terms.shape[1]%2:terms=np.pad(terms,((0,0),(0,1),(0,0)))
            terms=terms[:,::2]+terms[:,1::2]
        sample[j:j+16]=terms[:,0]
    full=v.radix_transform(sample.T,tw,-1).T/count
    omit=np.r_[np.arange(-320,-100),np.arange(101,321)]
    tail=np.sum(abs(full[omit%count]))
    print("anchor omitted angular coefficient l1",tail,flush=True)
    assert tail<3.68e-7
    return full[SPATIAL%count]

def interpolation():
    nodes=list(range(-5,7));leb=arb(0);chord=arb(0)
    for i in range(512):
        x=arb(2*i+1,1)/1024;l=arb(0);c=arb(0)
        for j in nodes:
            w=arb(1)
            for k in nodes:
                if k!=j:w*= (x-k)/(j-k)
            l+=abs(w)
            c+=abs(w)*abs(j*(j-1))/2
        leb=leb.max(l);chord=chord.max(c)
    factor=math.prod((arb(i)+arb(1)/2)**2 for i in range(6))/math.factorial(12)
    print("Lebesgue and chord constants",float(leb.upper()),float(chord.upper()),flush=True)
    return float(leb.upper())+1e-12,float(chord.upper())+1e-12,factor

def gamma_moment(n,j,base):
    nu=arb(n)-arb(1)/2
    pref=abs(math.prod(nu-i for i in range(j)))*(base/2)**j
    shape=arb(n)+arb(1)/2
    term=math.prod(shape+i for i in range(j)); total=term
    power=max(0,(n-j+1)//2)
    for h in range(1,power+1):
        term=term*(power-h+1)/h*(base/2)**2*(shape+j+2*h-2)*(shape+j+2*h-1)
        total+=term
    return pref*total

def derivative_errors(a,anchor,factor):
    q=1/(16*arb("2.7"));maximum=arb(LAST)/NR
    stem=v.hankel_sequence(1/(q*maximum),100)
    am=[arb(0) for _ in range(101)]
    af=[arb(0) for _ in range(213)]
    radial=[arb(0) for _ in range(101)]
    for m,row in zip(SPATIAL,a):
        n=abs(int(m)); ratio=abs(stem[n]/anchor[n]);mag=arb(0)
        for l,z in zip(INC,row):
            value=abs(v.from_dyadic(z));mag+=value
            af[abs(int(m-l))]+=ratio*value
        am[n]+=ratio*mag
        radial[n]+=mag*(2/v.pi).sqrt()/abs(anchor[n])
    def product_norm(z,j):
        return sum(math.comb(j,i)*z[i]*z[j-i] for i in range(j+1))
    errors=[]
    for col in (am,af):
        z=[sum(w*i**j for i,w in enumerate(col)) for j in range(13)]
        errors.append(product_norm(z,12)*factor*(2*v.pi/M)**12)
    rad=[sum(w*gamma_moment(i,j,q*maximum) for i,w in enumerate(radial)) for j in range(13)]
    errors.append(q*(maximum*product_norm(rad,12)+12*product_norm(rad,11))*factor/NR**12)
    print("12th order pure remainders",*[float(x.upper()) for x in errors],flush=True)
    return np.array([float(x.upper())+1e-14 for x in errors])

def far_end(a,anchor):
    r=arb("2.7")*NR/START
    hr=v.hankel_sequence(16*r,100)
    ratios=np.array([v.midpoint(h/g,arb("1e-15")) for h,g in zip(hr,anchor)])
    c=a*ratios[abs(SPATIAL),None]
    count=2048
    roots=np.array([v.midpoint(z,arb("1.3e-16")) for z in v.angular_nodes(count)])
    arr=np.zeros((len(a),count),complex);arr[:,(-INC)%count]=c
    vals=v.radix_transform(arr,roots,1)
    bound=max(np.sum(abs(vals),axis=0))+(2*np.pi/count)**2*np.sum(abs(c)*(INC**2))/8+4e-6
    print("uniform outgoing bound beyond",float(r),bound,flush=True)
    assert bound<.70
    return bound

def sweep(a,anchor,leb,c1,remainder,far_bound):
    nodes=np.array([v.midpoint(z,arb("1.3e-16")) for z in v.angular_nodes(M)])
    xidx=SPATIAL[:,None]%M;yidx=(SPATIAL[:,None]-INC[None,:])%M
    arg=np.minimum(np.arange(M),M-np.arange(M))
    peaks=np.zeros((LAST+1,M))
    dif=np.zeros((LAST+1,3,M))
    history=[]
    for j in range(LAST+1):
        if j==0:out=np.zeros((M,M),float)
        else:
            rr=arb("2.7")*NR/j;hr=v.hankel_sequence(16*rr,100)
            ratio=np.array([v.midpoint(h/g,arb("1e-15")) for h,g in zip(hr,anchor)])
            w=a*ratio[abs(SPATIAL),None]
            assert np.sum(abs(w))<60
            f=np.zeros((M,M),complex);f[xidx,yidx]=w
            z=v.radix_transform(v.radix_transform(f,nodes,1).T,nodes,1).T
            out=z.real*z.real+z.imag*z.imag
        dx=np.max(abs(np.roll(out,1,axis=0)+np.roll(out,-1,axis=0)-2*out),axis=1)
        dy=np.max(abs(np.roll(out,1,axis=1)+np.roll(out,-1,axis=1)-2*out),axis=1)
        peaks[j]=np.max(out,axis=1)
        dif[j,0]=dx;dif[j,1]=dy
        if len(history)>=2:dif[j-1,2]=np.max(abs(out+history[0]-2*history[1]),axis=1)
        history.append(out)
        if len(history)>2:history.pop(0)
    coef=np.array([1,leb,leb*leb])
    er=np.sort(remainder)[::-1]@coef
    def continuous(phi,rmin):
        top=min(NR,math.ceil(NR*2.7/rmin+1e-12))
        maximum=far_bound;location=None
        for j in range(START,top):
            m0=max(0,math.floor(phi(j/NR)*M/(2*np.pi)-1e-12))
            core=arg>=m0;extra=arg>=max(0,m0-7)
            node=np.max(peaks[j:j+2,core])
            d2=np.max(dif[j-5:j+7][:,:,extra],axis=(0,2))
            dd=np.sort(d2+5e-8)[::-1]@coef
            value=np.sqrt(node+2e-8+c1*dd+er+1e-10)+4e-6
            if value>maximum:maximum,location=value,j
        return maximum,location
    for angle,r in SECTORS:
        high,location=continuous(lambda t:angle*np.pi/180,r)
        print("sector",angle,r,"max native",high,"inverse radius cell",location,flush=True)
        caps={60:.896,45:.830,30:.772,20:.844,15:.794,10:.924,5:.834,0:.990}
        assert high<caps[angle]
    for width in (1.6,1.7,1.8,1.9,2.0,2.1,2.2,2.3,2.4,2.5,2.6):
        high,location=continuous(lambda t:np.arcsin(min(1,width*t/2.7)),2.7)
        print("forward cylinder width",width,"max native",high,"inverse radius cell",location,flush=True)
        if width==2.1:assert high<.99644

if __name__=="__main__":
    a=extract();leb,c1,factor=interpolation()
    v.ctx.prec=448
    anchor=v.hankel_sequence(16*arb("2.7"),100)
    remainder=derivative_errors(a,anchor,factor)
    far_bound=far_end(a,anchor)
    sweep(a,anchor,leb,c1,remainder,far_bound)
