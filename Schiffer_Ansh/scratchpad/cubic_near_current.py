"""Forward current on the near polar annulus, using the native point sources."""
import argparse
import hashlib
import math
import os
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
import cubic_outer_current_certificate as outer
arb=outer.arb;v=outer.v


def native_bank():
    path=next(p for p in (v.SCRATCH/'cubic-incidence-mfs448.npz',outer.pilot['HERE'].parent/'radiation'/'cubic-incidence-mfs448.npz') if p.is_file())
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='72c5a1c13d9d7d539eda5e6ba3dac1c370c0ab3adcc3f1a1c54f8c1f2bb0dc39'
    data=np.load(path); return data['sources'],data['modes'],data['coefficients']


def prepare(np_,na):
    v.ctx.prec=320; tr=v.Trial(); src,modes,coeff=native_bank();assert np.array_equal(src,tr.src)
    theta=np.asarray([v.midpoint(z,arb('1.3e-16')) for z in v.angular_nodes(np_)])
    roots=np.asarray([v.midpoint(z,arb('1.3e-16')) for z in v.angular_nodes(na)])
    wall_count=65536; omega=np.asarray([v.midpoint(z,arb('1.3e-16')) for z in v.angular_nodes(wall_count)])
    aa=np.asarray([complex(z) for z in v.a]); wall=2*omega+omega.conj()*(aa[0]+omega.conj()*(aa[1]+omega.conj()*aa[2]));angle=np.unwrap(np.angle(wall))
    assert min(np.diff(angle))>1e-6 and np.max(abs(wall))<2.525
    wa=np.r_[angle-2*np.pi,angle,angle+2*np.pi];wr=np.tile(abs(wall),3)
    j=np.searchsorted(wa,np.angle(theta));wall_lower=np.minimum.reduce([wr[j+i] for i in (-2,-1,0,1)])-2.776*(2*np.pi/wall_count)-1e-7
    return tr,src,modes,coeff,theta,roots,wall_lower


def material(r,ids,pre):
    tr,src,modes,co,theta,roots,wall=pre; na=len(roots)
    z=float(r)*theta[ids%len(theta)];off=z[:,None]-src;dist=abs(off);valid=np.min(dist,axis=1)>.126
    x=16*np.maximum(dist,.1251); idx=np.rint(16*x).astype(int);h=x-idx/16;idx-=tr.first
    assert np.min(idx)>=0 and np.max(idx)<len(tr.table)
    pot=tr.table[idx,-1];der=np.zeros_like(pot)
    for k in range(tr.table.shape[-1]-2,-1,-1):
        der=der*h+pot;pot=pot*h+tr.table[idx,k]
    direction=off/np.maximum(dist,1e-16)
    rows=np.concatenate((pot,der*direction.real,der*direction.imag))@co
    bank=np.zeros((len(rows),na),complex);bank[:,(-modes)%na]=rows
    value,X,Y=np.split(v.radix_transform(bank,roots,1),3)
    plane=v.unit_exp(16*(z.real[:,None]*roots.real+z.imag[:,None]*roots.imag));u=plane-value
    vd=1j*plane-(roots.real*X+roots.imag*Y);vt=roots.imag*X-roots.real*Y
    mass=abs(u)**2+abs(vd)**2+abs(vt)**2
    q=outer.pilot['quadratic'](u,vd,vt)-.01*mass
    cap=np.max(np.stack([abs(u),abs(vd),abs(vt)]),axis=(0,2))
    q[(cap>=4)|(~valid)]=0
    return q,valid,cap,np.min(dist,axis=1)


def angular_remainder(n,na,coeff,modes):
    inc=[1.];ma=np.sum(abs(coeff),axis=0)*(1+1e-12); freq=abs(modes).astype(float)+1
    for j in range(n):inc.append(46*sum(math.comb(j,t)*inc[t] for t in range(j+1)))
    mm=inc+np.asarray([sum(ma*freq**j) for j in range(n+1)])
    return 1.34*sum(math.comb(n,j)*mm[j]*mm[n-j] for j in range(n+1))*(2*math.pi/na)**n*math.prod((j+.5)**2 for j in range(n//2))/math.factorial(n)*(1+1e-10)


def contour_error(n,h,width):
    return 4e11/(1-h/(2*width))*math.prod(((i+.5)*h)**2/(width**2-((i+.5)*h)**2) for i in range(n//2))*(1+1e-10)


def exact(raw,ip,ia,tables,limit):
    matrices=[t[1] for t in tables];nr,np_,na=[len(t) for t in matrices]; lo=tables[2][0]; out=[]
    for start in range(0,len(ip),16):
        p=ip[start:start+16,None,None]+np.arange(np_)[None,:,None];a=(ia[start:start+16,None,None]+np.arange(lo,lo+na)[None,None,:])%raw[0].shape[1]
        xx=np.stack([z[p,a] for z in raw],axis=1)
        for i,M in enumerate(matrices,1):xx=np.moveaxis(np.moveaxis(xx,i,-1)@M.T,-1,i)
        lower=np.min(xx,axis=(1,2,3));out.extend(lower)
    return np.asarray(out)


def sector(args,pre,first,last):
    tr,src,modes,co,theta,dirs,wall=pre;na=len(dirs);nt=len(theta);npa=args.spatial;nra=args.spatial;naa=args.incidence
    radial,spatial,angular=[outer.matrix(n) for n in (nra,npa,naa)];Lr,Lp,La=[np.max(abs(t[1]).sum(axis=1))+1e-10 for t in (radial,spatial,angular)]
    a=arb(args.a);b=arb(args.b);hr=(b-a)/args.radial;hp=2*np.pi/nt;ha=2*np.pi/na
    rr=contour_error(nra,float(hr),.108);rp=contour_error(npa,hp,.039);ra=angular_remainder(naa,na,co,modes)
    loss=rr+Lr*rp+Lr*Lp*ra
    physical=1.3e-10;arithmetic=1.9e-8;limit=physical+arithmetic+loss
    print('sector',first,last,'loss',rr,rp,ra,'total',limit,flush=True)
    left,Tr,_,_=radial; top=left+nra-1; lp=spatial[0];inds=np.arange(first+lp,last+lp+npa-1);centers=np.arange(first,last)
    raw=[];layers=[];good=[];gdist=[];values=[];floor=10.;fail=0;tested=0;fallback=0;clear=4.;maxval=0.
    # Halfplane is included whenever some angular coordinates of the box can satisfy it.
    forward=(np.cos((centers[:,None]+.5)*hp-(np.arange(na)[None,:]+.5)*ha)>-(ha+hp)/2-1e-10)
    for i in range(left,args.radial+top):
        r=a+i*hr;q,valid,cap,dd=material(r,inds,pre)
        l,h=outer.reduce_bounds(q,q,1,angular,True);l,h=outer.reduce_bounds(l,h,0,spatial);raw.append(q);layers.append((l,h));good.append(valid);gdist.append(dd);values.append(cap)
        if len(layers)<nra:continue
        if len(layers)>nra:
            for buf in (raw,layers,good,gdist,values):buf.pop(0)
        ir=i-top; rhi=float(a+(ir+1)*hr)
        # A polar cell wall radius is >= its endpoint bound minus the radial profile's Lipschitz change.
        outerwall=np.maximum(wall[centers%nt],wall[(centers+1)%nt])-4.26*hp
        active=rhi>=outerwall+.008-1e-10
        where=np.nonzero(active)[0];mask=active[:,None]&forward
        if len(where):
            idx=where[:,None]+np.arange(npa);clear=min(clear,float(np.min(np.stack(gdist)[:,idx])));maxval=max(maxval,float(np.max(np.stack(values)[:,idx])));
            assert clear>.131 and maxval<4,(first,ir,clear,maxval)
        lower=outer.reduce_bounds(np.stack([l for l,h in layers]),np.stack([h for l,h in layers]),0,radial)[0][0]
        weak=mask&(lower<=limit+args.buffer);px,ax=np.nonzero(weak);fallback+=len(px)
        if len(px):lower[px,ax]=exact(raw,px,ax,(radial,spatial,angular),limit)
        floor=min(floor,float(np.min(np.where(mask,lower,10.))));fail+=int(np.sum(mask&(lower<=limit)));tested+=int(np.sum(mask))
        if ir%32==0 or ir==args.radial-1: print('slice',first,ir,'min',floor-limit,'failed',fail,'fallback',fallback,'checked',tested,'clearance',clear,'max field',maxval,flush=True)
    return floor-limit, fail,tested


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--a',default='2.25');p.add_argument('--b',default='2.7');p.add_argument('--radial',type=int,default=180);p.add_argument('--theta',type=int,default=6144);p.add_argument('--alpha',type=int,default=1024);p.add_argument('--spatial',type=int,default=24);p.add_argument('--incidence',type=int,default=32);p.add_argument('--start',type=int,default=0);p.add_argument('--end',type=int,default=1);p.add_argument('--block',type=int,default=128);p.add_argument('--buffer',type=float,default=1e-8);args=p.parse_args()
    pre=prepare(args.theta,args.alpha)
    for j in range(args.start,args.end):
        print('result',j,sector(args,pre,j*args.block,min((j+1)*args.block,args.theta)),flush=True)
