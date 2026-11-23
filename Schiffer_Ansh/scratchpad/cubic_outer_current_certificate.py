"""Continuous tensor certificate for the current, using local Bernstein ranges."""
import argparse
from fractions import Fraction as F
import math
import os
from pathlib import Path
import runpy
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
pilot=runpy.run_path(str(Path(__file__).with_name('cubic_outer_current.py')))
arb=pilot['arb']; co=pilot['co']; v=pilot['v']; shadow=pilot['shadow']; m=co.SPATIAL


def matrix(n):
    """Degree-(n-1) central Lagrange values to Bernstein controls on [0,1]."""
    nodes=[j for h in range(n//2) for j in (-h,h+1)]
    power=[F(1)]; terms=[]; exact=[[F(0)]*n for i in range(n)]; change=np.zeros((n,n)); left=min(nodes)
    for j in range(n):
        values=[sum(c*F(math.comb(i,h),math.comb(n-1,h)) for h,c in enumerate(power) if h<=i) for i in range(n)]
        start=min(nodes[:j+1]); c=[(-1)**(j-h)*math.comb(j,h) for h in range(j+1)]
        for i in range(n):
            for h,weight in enumerate(c):exact[i][start-left+h]+=values[i]*weight
        terms.append((start,float(max(abs(x) for x in values))+1e-15))
        power=[(x-nodes[j]*y)/(j+1) for x,y in zip([F(0)]+power,power+[F(0)])]
    for i in range(n):
        change[i,-left]=1-i/(n-1); change[i,1-left]=i/(n-1)
    raw=np.array(exact,dtype=float)
    return left,raw,terms,np.max(abs(raw-change),axis=0)+1e-14


def reduce_bounds(lo,hi,axis,tables,periodic=False):
    """Enclose all controls over this axis, preserving interval input from prior axes."""
    left,T,terms,extra=tables; n=len(T); end=n+left-1
    def prep(a):
        a=np.moveaxis(a,axis,0)
        return np.concatenate((a[left:],a,a[:end]),axis=0) if periodic else a
    low=prep(lo); high=prep(hi); count=len(low)-n+1
    center=(low+high)/2; radius=(high-low)/2
    error=np.zeros_like(low[:count]); shift=-left
    for k,c in enumerate(extra):error+=c*radius[k:k+count]
    for j in range(1,n):
        center=np.diff(center,axis=0)
        if j>=2:
            start,c=terms[j]; k=start-left; error+=c*abs(center[k:k+count])
    low=np.minimum(low[shift:shift+count],low[shift+1:shift+1+count])-error
    high=np.maximum(high[shift:shift+count],high[shift+1:shift+1+count])+error
    assert np.max(abs(low))<32 and np.max(abs(high))<32
    return np.moveaxis(low,0,axis),np.moveaxis(high,0,axis)


def bounds(n,coeff,R0,R1,anchor,h,angular_sine=1.):
    # Pure derivative moment bounds of the scalar Q-.01 mass; both P/S and
    # both conjugate factors are differentiated on the real coordinate axes.
    H=v.hankel_sequence(16*R0,101+n)
    raw=np.array([[float(abs(v.from_dyadic(z)).upper())*(1+1e-14) for z in row] for row in coeff]); la=co.INC
    mom=np.zeros((3,n+1)); mass=raw.sum(axis=1)*(1+1e-12)
    base=np.array([float(abs(x).upper())*(1+1e-14) for x in H]); den=np.array([float(abs(x).lower())*(1-1e-14) for x in anchor]); freq=abs(m[:,None]-la[None,:]).astype(float)
    for j in range(n+1):
        for shift in (0,1,-1):
            ix=abs(m+shift);rat=base[ix]/den[abs(m)]
            a=np.sum(raw*freq**j*rat[:,None])
            p=np.sum(mass*ix.astype(float)**j*rat)
            rad=sum(math.comb(j,t)*base[abs(m+shift+j-2*t)] for t in range(j+1))/den[abs(m)]
            mom[:,j]=np.maximum(mom[:,j],[np.sum(mass*rad)*8**j,p,a])
    assert mom[:,0].max()<50
    incident=[1.]
    for j in range(n):
        # Derivatives of exp(i16r cos(phi)), |d^j phase|<=16R1.
        incident.append(float(16*R1)*sum(math.comb(j,t)*incident[t]*(angular_sine if (j-t+1)%2 else 1) for t in range(j+1)))
    mom[0]+=np.array([16.**j for j in range(n+1)]);mom[1]+=incident;mom[2,0]+=1.
    factor=math.prod((i+.5)**2 for i in range(n//2))/math.factorial(n)
    return np.array([1.34*factor*step**n*sum(math.comb(n,j)*mm[j]*mm[n-j] for j in range(n+1))*(1+1e-10) for mm,step in zip(mom,h)])


def one(args):
    n=args.order; tables=matrix(n); left,T,_,_=tables; upper=n+left-1
    assert sum(c*2**j for j,(_,c) in enumerate(tables[2]) if j>=2)<5 and sum(tables[3])<1
    v.ctx.prec=448; a,b=arb(args.a),arb(args.b); hr=(b-a)/args.radial
    coeff=pilot['shared']['coefficient_bank']();anchor=v.hankel_sequence(16*arb('2.7'),100)
    alpha=shadow.reducer(coeff,args.alpha); Hphi=2*math.pi/args.phi
    geom=pilot['geometry'](args.phi,args.alpha,math.asin(2.1/float(a))+(n//2+1)*Hphi)
    lowrad=a+left*hr;highrad=b+(upper-1)*hr
    assert np.max(abs(geom[0]))<1.5
    D=bounds(n,coeff,lowrad,highrad,anchor,[float(hr),Hphi,2*math.pi/args.alpha],float(max(abs(geom[1].imag)))+1e-12);leb=np.max(abs(T).sum(axis=1))+1e-11
    # Place the largest analytic error in the first telescoping position.
    loss=sum(x*leb**j for j,x in enumerate(sorted(D,reverse=True)));native=1e-8; rounding=1e-8
    print('nodes/order',args.radial,args.phi,args.alpha,n,'scalar remainder by axis',D,'leb',leb,'total',loss,'physical budget',native,flush=True)
    geomphi=geom[0][-left:len(geom[0])-upper]; geomend=geomphi+Hphi
    layers=[]; raw=[]; total=0; minraw=10.; worst=10.; rough=0; coarse=0
    for i in range(left,args.radial+upper):
        r=a+i*hr; f=pilot['field'](r,alpha,anchor,geom)
        q=pilot['quadratic'](*f)-.01*sum(abs(x)**2 for x in f)
        assert max(np.max(abs(x)) for x in f)<4 and np.max(abs(q))<7
        rl,rh=reduce_bounds(q,q,1,tables,True);rl,rh=reduce_bounds(rl,rh,0,tables)
        layers.append((rl,rh));raw.append(q);
        if len(layers)<n:continue
        if len(layers)>n:layers.pop(0);raw.pop(0)
        ir=i-upper; curr=a+ir*hr
        low=reduce_bounds(np.stack([l for l,h in layers]),np.stack([h for l,h in layers]),0,tables)[0][0]
        sine=geom[1].imag
        start=sine[-left:len(sine)-upper];end=sine[-left+1:len(sine)-upper+1]
        mask=(np.maximum(0,np.maximum(start,-end))*float(curr)<2.1000000001)[:,None]
        limit=loss+native+rounding; target=limit+2.2e-7
        miss=mask&(low<=target); bad=int(miss.sum());coarse+=bad
        minraw=min(minraw,float(np.min(np.where(mask,low,10.))))
        if bad:
            ip,ia=np.nonzero(miss); fine=exact_boxes(raw,ip,ia,T,left,target,args.subdiv); low[ip,ia]=fine
        worst=min(worst,float(np.min(np.where(mask,low,10.))));rough+=int(np.sum(mask&(low<=limit)));total+=int(mask.sum())*args.alpha
        if ir%8==0 or ir==args.radial-1:
            print('radial cell',ir,'of',args.radial,'r',float(curr),'coarse fails',coarse,'remaining',rough,'boxes',total,'control lower',worst,'net',worst-limit,flush=True)
    return worst-loss-native-rounding


def exact_boxes(raw,ip,ia,T,left,limit,subdiv):
    n=len(T); result=[]
    for k in range(0,len(ip),48):
        pp=ip[k:k+48,None,None]+np.arange(n)[None,:,None]; aa=(ia[k:k+48,None,None]+np.arange(left,left+n)[None,None,:])%raw[0].shape[1]
        vals=np.stack([r[pp,aa] for r in raw],axis=1)
        for axis in (1,2,3):vals=np.moveaxis(np.moveaxis(vals,axis,-1)@T.T,-1,axis)
        candidate=vals.min(axis=(1,2,3)); miss=candidate<=limit
        if subdiv and miss.any():
            for i in np.flatnonzero(miss):candidate[i]=subdivide(vals[i],limit,subdiv)
        result.extend(candidate)
    return np.asarray(result)


def subdivide(poly,limit,depth):
    ans=poly.min()
    if not depth or ans>limit:return ans
    # Split the axis with the largest first Bernstein differences.
    axis=int(np.argmax([np.max(abs(np.diff(poly,axis=i))) for i in range(3)]))
    p=np.moveaxis(poly,axis,0); lo=[p[0]];hi=[p[-1]]
    for j in range(len(p)-1):
        p=(p[:-1]+p[1:])/2;lo.append(p[0]);hi.append(p[-1])
    return min(subdivide(np.moveaxis(np.stack(l),0,axis),limit,depth-1) for l in (lo,hi[::-1]))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--a',default='2.7');p.add_argument('--b',default='3.1');p.add_argument('--phi',type=int,default=1024);p.add_argument('--alpha',type=int,default=1024);p.add_argument('--radial',type=int,default=40);p.add_argument('--order',type=int,default=16);p.add_argument('--subdiv',type=int,default=3);p.add_argument('--all',action='store_true')
    args=p.parse_args()
    bands=[('2.7','3.1',40),('3.1','4.1',67),('4.1','5.1',67),('5.1','6.5',84)] if args.all else [(args.a,args.b,args.radial)]
    for args.a,args.b,args.radial in bands:
        lower=one(args);print('net continuous bound',args.a,args.b,lower,flush=True)
        assert lower>2.2e-7
