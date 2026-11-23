"""Bound potential hidden cross-sectional area with compensated angular cells."""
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
scratch=next(p for p in here.parents if (p/"cubic-forward-shadow-nonzero.py").is_file())
shadow=runpy.run_path(str(scratch/"cubic-forward-shadow-nonzero.py"))
co,v=shadow["co"],shadow["v"]
arb=v.arb

def transformed(R,b,nr,nphi,nalpha,coeff,anchor):
    # A common multiplicative phase exp(-ikr) leaves every physical zero fixed.
    exact_angles=[arb(".9")*j/nphi for j in range(-nphi-6,nphi+7)]
    def nearest(a):
        q=float(a)
        assert abs(arb(q)-a)<arb("3e-16")
        return q
    angles=np.array([nearest(p) for p in exact_angles])
    angular=shadow["reducer"](coeff,nalpha)
    factors=v.unit_exp(angles[:,None]*co.SPATIAL[None,:])
    sines=np.array([nearest(p.sin()) for p in exact_angles])
    phase_shift=np.array([nearest(p.cos()-1) for p in exact_angles])
    for i in range(-5,nr+7):
        rad=R+(b-R)*i/nr
        hr=v.hankel_sequence(16*rad,100)
        carrier=(-v.ii*16*rad).exp()
        ratio=np.array([v.midpoint(carrier*h/a,arb("1e-14")) for h,a in zip(hr,anchor)])
        plane=v.unit_exp(16*float(rad)*phase_shift)
        radial=factors*ratio[abs(co.SPATIAL)]
        field=plane[:,None]-radial@angular
        derivative=(-16j*float(rad)*sines*plane)[:,None]-(radial*(1j*co.SPATIAL))@angular
        yield field,derivative

def localmax(a,axis,first,last):
    out=np.roll(a,-first,axis)
    for j in range(first+1,last+1):
        np.maximum(out,np.roll(a,-j,axis),out=out)
    return out

def axis_surplus(a,axis):
    # Exact 12-point Everett interpolant minus its endpoint chord.
    out=np.zeros(a.shape)
    val=a
    for j in range(1,6):
        val=np.roll(val,-1,axis)-2*val+np.roll(val,1,axis)
        out+=(math.factorial(j)**2/math.factorial(2*j+1))*localmax(abs(val),axis,0,1)
    return out

def r_surplus(layers):
    val=layers
    out=np.zeros(layers[0].shape)
    for j in range(1,6):
        val=[val[i]+val[i+2]-2*val[i+1] for i in range(len(val)-2)]
        k=5-j
        out+=(math.factorial(j)**2/math.factorial(2*j+1))*np.maximum(abs(val[k]),abs(val[k+1]))
    return out

def constants(R,b,nr,nphi,nalpha,coeff,anchor):
    h=(b-R)/nr
    low=R-5*h
    high=b+6*h
    hs=v.hankel_sequence(16*low,112)
    # Each direction is interpolated at the centered twelve equispaced nodes.
    # The normalized node product has maximum at the midpoint by paired factors.
    fact=math.prod((arb(i)+arb(1)/2)**2 for i in range(6))/math.factorial(12)
    row=[sum(abs(v.from_dyadic(z)) for z in a) for a in coeff]
    padded_mass=sum(w*abs(hs[abs(int(n))]/anchor[abs(int(n))]) for n,w in zip(co.SPATIAL,row))
    assert padded_mass<100
    da=arb(0); dp=arb(0); dr=arb(0)
    for n,w,a in zip(co.SPATIAL,row,coeff):
        n=int(n)
        scale=abs(hs[abs(n)])/abs(anchor[abs(n)])
        da+=scale*sum(abs(v.from_dyadic(z))*abs(n-int(l))**12 for z,l in zip(a,co.INC))
        dp+=scale*w*abs(n)**12
        radial=sum(math.comb(12,j)/2**j*sum(math.comb(j,m)*abs(hs[abs(abs(n)-j+2*m)])
                   for m in range(j+1)) for j in range(13))
        dr+=w*16**12*radial/abs(anchor[abs(n)])
    # Bell recurrence for exp(i 16r(cos(phi)-1)) as a function of phi.
    bell=[arb(1)]
    for j in range(1,13):
        bell.append(sum(math.comb(j-1,i-1)*16*high*bell[j-i] for i in range(1,j+1)))
    dp+=bell[12]
    frequency=16*(1-(arb(".9")*(1+arb(6)/nphi)).cos())
    dr+=frequency**12
    assert 16*high+192/frequency<192 and 16*high+12<192
    errs=[fact*x*s**12 for x,s in ((dr,h),(dp,arb(".9")/nphi),(da,2*v.pi/nalpha))]
    # The actual centered Lebesgue constant on [0,1] is <2.
    return [float(x.upper())+1e-15 for x in errs]

def fourcorners(left,right):
    return [np.roll(np.roll(layer,-ip,0),-ia,1)
            for layer in (left,right) for ip in (0,1) for ia in (0,1)]

def band(a,b,nr,nphi,nalpha,cache):
    assert 2.7<=a<b<=7 and nr>=4 and nphi>=48 and nalpha>=512 and nalpha&(nalpha-1)==0
    R=arb(str(a)); end=arb(str(b))
    if cache and cache.is_file():
        coeff=np.load(cache)
    else:
        coeff=co.extract()
        if cache: np.save(cache,coeff)
    if cache:
        print("exploration cache SHA",hashlib.sha256(cache.read_bytes()).hexdigest(),flush=True)
    assert np.sum(abs(coeff))<60
    v.ctx.prec=448
    anchor=v.hankel_sequence(16*arb("2.7"),100)
    assert co.interpolation()[0]<2
    trunc=constants(R,end,nr,nphi,nalpha,coeff,anchor)
    print("grid",a,b,nr,2*nphi,nalpha,"pure remainder r,phi,alpha",trunc,flush=True)
    ell=2.
    solution_error=.00000090
    error=solution_error+trunc[0]+ell*trunc[1]+ell**2*trunc[2]+2e-8
    angular_centers=(np.arange(-nphi,nphi)+.5)*(.9/nphi)
    mask_indices=np.arange(2*nphi)[:,None]
    area=np.zeros(nalpha)
    max_span=0; raw_area=np.zeros(nalpha); nbad=0; best_margin=float("inf")
    layers=[[],[]]; extras=[[],[]]
    for j,pair in enumerate(transformed(R,end,nr,nphi,nalpha,coeff,anchor)):
        # P_r P_phi P_alpha - L_r L_phi L_alpha, begin with raw angular alpha.
        for w,field in enumerate(pair):
            ea=axis_surplus(field,1)
            ep=axis_surplus(field,0)
            angular=localmax(ea,0,0,1)+ell*localmax(ep,1,-5,6)
            layers[w].append(field);extras[w].append(angular)
            if len(layers[w])>12:
                layers[w].pop(0);extras[w].pop(0)
        if len(layers[0])<12: continue
        i=j-11
        if i>=nr:break
        rad=a+(b-a)*i/nr
        top=a+(b-a)*(i+1)/nr
        left,right=layers[0][5:7]
        extra=np.maximum(extras[0][5],extras[0][6])
        # Remaining (P_r-L_r)P_phi P_alpha uses all twelve transverse nodes.
        er=localmax(localmax(r_surplus(layers[0]),0,-5,6),1,-5,6)
        extra+=ell**2*er
        center=(left+right+np.roll(left,-1,0)+np.roll(right,-1,0))/4
        center+=np.roll(center,-1,1)
        rot=np.conj(center)/np.maximum(abs(center),1e-100)
        minimum=np.minimum.reduce([np.real(value*rot) for value in fourcorners(left,right)])
        weak=(minimum<=extra+error)[6:-7]
        # Other points on the same circle can traverse the complementary angle
        # outside the possible root span, all the way to the known far sector.
        angular_limit=(arb("2.1")/(R+(end-R)*i/nr)).asin()
        weak&=(abs(angular_centers[:,None])<float(angular_limit.upper())+.5*.9/nphi+1e-9)
        first=np.min(np.where(weak,mask_indices,2*nphi),axis=0)
        last=np.max(np.where(weak,mask_indices,-1),axis=0)
        span=np.maximum(0,last+1-first)*(.9/nphi)
        raw_area+=(top**2-rad**2)*.5*span
        if np.any(span>0):
            inner=(mask_indices>=first)&(mask_indices<=last)
            corners=[value[6:-7] for value in fourcorners(*layers[1][5:7])]
            direction=sum(np.sum(np.where(inner,x,0),axis=0) for x in corners)
            direction=np.conj(direction)/np.maximum(abs(direction),1e-100)
            projection=np.minimum.reduce([np.real(c*direction) for c in corners])
            ed=np.maximum(extras[1][5],extras[1][6])+ell**2*localmax(localmax(
                    r_surplus(layers[1]),0,-5,6),1,-5,6)
            derivative_error=.00030+192*(error-solution_error)+1e-7
            good=np.all(~inner | (projection>ed[6:-7]+derivative_error),axis=0)
            margin=np.min(np.where(inner,projection-ed[6:-7]-derivative_error,np.inf),axis=0)
            best_margin=min(best_margin,np.min(margin))
            span=np.where(good,0,span)
        area+=(top**2-rad**2)*.5*span
        nbad+=int(np.count_nonzero(span))
        max_span=max(max_span,float(np.max(span)))
    print("area maximum",max(area),"minimum",min(area),"widest angular span",max_span,
          "raw value-only maximum",max(raw_area),"unresolved slice count",nbad,
          "minimum tested derivative margin",best_margin,flush=True)
    return np.where(area==0,0,area*(1+1e-9)+1e-12)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--band",nargs=2,type=float,required=True)
    parser.add_argument("--grid",nargs=3,type=int,default=(32,144,512))
    parser.add_argument("--cached",action="store_true")
    parser.add_argument("--max-area",type=float,default=None)
    args=parser.parse_args()
    upper=band(*args.band,*args.grid,here/"cubic-ghost-anchor-cache.npy" if args.cached else None)
    if args.max_area is not None: assert max(upper)<=args.max_area
