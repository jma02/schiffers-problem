"""Certify forward wall boxes at native radius 2.301 with the affine rim test."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from math import ceil, factorial
from functools import cache
from importlib import import_module
from pathlib import Path
from unittest.mock import patch
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
native = import_module("305-axial-caps")
moment = import_module("326-contact-moment")
p = native.project
pa = p.paired
Iv, Cx, const = p.Iv, p.Cx, p.const
a, tilt, kappa = F(2301,1000), F(2,25), F(628,625)
terminal = (F(50063,8192), F(102549707,16777216), F(100,1024), F(101,1024))
cell = (F(50063,8192), F(51285195,8388608), F(25,256), F(51,512))
N, J = 27, 24
n = np.r_[np.arange(N+1),np.arange(1,N+1)]
m = len(n)
K = (F(7,8),F(1,8))
opt = F(5,8)


def cat(parts, axis):
    return Iv(np.concatenate([v.lo for v in parts],axis),np.concatenate([v.hi for v in parts],axis))


def tr(x):
    return Iv(x.lo.T,x.hi.T)


def product(x,y):
    # The original rigorous product limits a dot product to 96 summands.
    if x.lo.shape[-1] > 80:
        return product(x[:,:80],y[:80])+product(x[:,80:],y[80:])
    return pa.enclose(*pa.product(pa.bounds(x),pa.bounds(y)))


def extrema(x, y):
    return Iv(const(x).lo,const(y).hi)


def select(l,r):
    o=np.arange(l,r+1)
    s=np.r_[o,N+o] if l else np.r_[o,N+o[1:]]
    return np.r_[s,m+s]


@cache
def rim():
    assert tilt**2 < (kappa**2-1)*(1-a*tilt)**2 and a*kappa < F(12,5)
    rows=moment.w.trace.bessel_rows(a,N+1)
    jj=pa.pack([moment.source.bounds(j) for j,y in rows])
    hh=pa.pack([Cx(moment.source.bounds(j),moment.source.bounds(y)) for j,y in rows])
    jn=jj[n]*Iv(n)/const(a)-jj[n+1]
    gg=(hh[n]*Iv(n)/const(a)-hh[n+1])/hh[n]
    jempty=pa.pack([moment.source.bounds(moment.w.trace.j_interval(i,kappa*a)) for i in range(N+2)])
    dn=Iv(n)/const(a)-const(kappa)*jempty[n+1]/jempty[n]
    two=Iv(2).sqrt()
    vv=cat([Iv([1]),Iv(np.ones(N))*two,Iv(np.zeros(N))],0)
    drive=Cx(vv*Iv((1j**n).real),vv*Iv((1j**n).imag))
    f0=drive*jj[n];g0=drive*jn
    I=Iv(np.eye(m))/Iv(n+1)[:,None].sqrt()
    zero=Iv(np.zeros((m,m)))
    fre=cat([I,zero,f0.re[:,None]],1);fim=cat([zero,I,f0.im[:,None]],1)
    gre=cat([gg.re[:,None]*I,-gg.im[:,None]*I,g0.re[:,None]],1)
    gim=cat([gg.im[:,None]*I,gg.re[:,None]*I,g0.im[:,None]],1)
    cross=np.zeros((m,m))
    for s in (range(N),range(N+1,m-1)):
        for k in s:cross[k,k+1]=cross[k+1,k]=.5
    special=np.zeros((m,m));special[0,1]=special[1,0]=1
    h=Iv(np.eye(m))+(Iv(cross)+Iv(special)*(1/two-.5))*const(a*tilt)
    T=Iv(np.zeros((2*m+1,2*m+1)))
    for key,ft,gt in ((K[0],fre,gre),(K[1],fim,gim)):
        hf,hg=product(h,ft),product(h,gt)
        A=product(tr(hf),dn[:,None]*hf-hg)
        T=T+(A+tr(A))*const(key/2)
    inv=Cx(Iv(np.ones(m)))/hh[n]
    z=Iv(np.zeros((m,1)))
    bre=cat([inv.re[:,None]*I,-inv.im[:,None]*I,z],1)
    bim=cat([inv.im[:,None]*I,inv.re[:,None]*I,z],1)
    O=product(tr(bre),bre)+product(tr(bim),bim)
    ell=product(drive.re[None,:],bre)+product(drive.im[None,:],bim)
    last=Iv(np.eye(2*m+1)[-1:,:])
    Q=product(tr(last),ell)
    return T+(O+(Q+tr(Q))*.5)*const(opt),hh


def certify_coercivity(A):
    # Inequality (4) of 326, in the K clock norm, for n >= 25.
    M=J+1;b=a*tilt
    rows=moment.w.trace.bessel_rows(a,M)
    assert a*a*moment.w.trace.abs2_bounds(rows[M-1])[1] < moment.w.trace.abs2_bounds(rows[M])[0]
    assert 2*M-1>=a*a
    assert (a*kappa)**2/(2*M*(1-(a*kappa)**2/(4*M)))<1
    d=F(53,20)
    assert d*d>7 and F(26,25)**2 > 1+F(2,M)
    c=1-d/M-(2*b+b*b)*(1+d/M)*F(26,25)
    # After reserving .01 against the unweighted normalized norm.
    assert c/a*F(M,M+1) > F(8,100)+F(3,40)
    low,high=select(1,J),select(J+1,J+2)
    mat=A[np.ix_(low,low)]
    cross=A[np.ix_(low,high)]
    clocks=Iv(np.array([.875]*4+[.125]*4))
    reduced=mat-product(cross/(clocks*const(F(3,40)))[None,:],tr(cross))
    eye=Iv(np.eye(len(low)))
    L=np.linalg.cholesky(reduced.mid()-.02*np.eye(len(low)))
    residual=reduced-product(Iv(L),Iv(L.T))-.02*eye
    assert np.max(np.sum(residual.mag(),axis=1))<.001
    return low


def contacts(box,rr,hh):
    with patch.multiple(p,A=a,setup=lambda:(pa.jet.w,None)):
        _,corners,_=p.symbols(box)
    bounded=[]
    for c,s,plane in corners:
        for t in rr:
            T=Iv(np.array([[1,0,0,0],[0,1,0,0],[0,0,1-float(t),-float(t)]]))
            assert F(float(t))==t
            re_rows=[];im_rows=[]
            for i in range(3):
                modes=[]
                for nn,family in zip(n,range(m)):
                    if nn>J:
                        modes.append(Cx(Iv(0)))
                        continue
                    source=c if family<=N else s
                    raw=sum((source[k,nn]*T[i,k] for k in range(4)),Cx(Iv(0)))
                    norm=Iv(1 if nn==0 else 2).sqrt()/Iv(nn+1).sqrt()
                    modes.append((raw/hh[nn])*norm)
                z=pa.pack(modes)
                ip=sum((plane[k]*T[i,k] for k in range(4)),Cx(Iv(0)))
                re_rows.append(cat([z.re,-z.im,Iv(np.array([ip.re.lo]),np.array([ip.re.hi]))],0))
                im_rows.append(cat([z.im,z.re,Iv(np.array([ip.im.lo]),np.array([ip.im.hi]))],0))
            bounded.append(pa.pack(re_rows+im_rows))
    return bounded


def tail():
    # The remote incident coefficients have magnitude <= sqrt(2) L_n. The
    # order-(n+2) Hankel majorizes every retained spatial jet derivative.
    r=F(6);w=moment.w
    upper=F(float(pa.fit.extended_hankel(np.array([6.]),J+3)[J+3][0].abs2().hi))
    lower=w.trace.abs2_bounds(w.trace.bessel_rows(a,J+1)[J+1])[0]
    ca=w.trace.ratio_previous(J,a);cr=w.trace.ratio_previous(J,r)
    ratio=(2*F(J+3)/r+cr)/(2*F(J+1)/a-ca)
    assert ratio< F(1,2)
    assert upper/lower/(1-ratio**2)<F(1,10**12)
    base=(a/2)**(J-2)/factorial(J-2)
    assert base<F(1,10**18)
    assert 1/lower < F(1,10**30)
    assert 1/(2*F(J+1)/a-ca)<F(1,10)
    # All four real coordinates per high order use the 1/sqrt(1+n) scale.
    contact_cost=4*2*2*(6*8)**2*upper/lower/((J+2)*(1-ratio**2))
    incident_cost=4*4*100**2*(J+3)**2*base**2/(1-F(1,4))
    optical_cost=4*4/lower/(1-F(1,100))
    assert contact_cost+incident_cost+optical_cost<F(1,10**8)
    assert 100*(J+3)**2*base**2/(1-F(1,4))<F(1,10**8)
    return F(1,10**8)


def verify_weighted(box,rr,chart,nsub):
    A,hh=rim();low=certify_coercivity(A);remote=tail()
    corners=contacts(box,rr,hh)
    Wmid=np.mean([z.mid() for z in corners],axis=0)
    small=select(1,15)
    mat=A.mid()[np.ix_(small,small)];wm=Wmid[:,small]
    saddle=np.block([[mat,wm.T],[wm,np.zeros((6,6))]])
    chartlo, charthi, bot, top=chart
    bound=10.
    for i in range(nsub):
        for j in range(nsub):
            x0=chartlo+(charthi-chartlo)*i/nsub
            x1=chartlo+(charthi-chartlo)*(i+1)/nsub
            y0=bot+(top-bot)*j/nsub
            y1=bot+(top-bot)*(j+1)/nsub
            b0=Cx(extrema(x0,x1)-1.125,extrema(y0,y1)-.375)
            physical=b0*hh[0]
            v=np.zeros(2*m+1);v[[0,m,-1]]=[physical.re.mid(),physical.im.mid(),1.]
            solution=np.linalg.solve(saddle,-np.r_[(A.mid()@v)[small],Wmid@v])
            v[small]=np.rint(solution[:-6]*2**35)/2**35
            dual=Iv(np.rint(solution[-6:]*2**35)/2**35)
            assert np.max(dual.mag())<8
            lo=v.copy();hi=v.copy()
            lo[[0,m]]=[physical.re.lo,physical.im.lo];hi[[0,m]]=[physical.re.hi,physical.im.hi]
            vr=Iv(lo[:,None],hi[:,None])
            av=product(A,vr);base=product(tr(vr),av)
            for w in corners:
                grad=av+product(tr(w),dual[:,None])
                cost=base+2*product(dual[None,:],product(w,vr))
                # Q(v+u) = Q(v) + 2 g.u + Q(u), Q(u) >= .01 ||u||^2.
                gn=product(tr(grad[low]),grad[low])
                result=cost-const(remote)-100*(gn+const(remote))
                endpoint=result.lo.item()
                if not np.isfinite(endpoint):
                    raise ArithmeticError("nonfinite weighted lower bound")
                bound=min(bound,endpoint)
    return bound


def lost_charts(mats,depth):
    # Keep indices of the small terminal Bernstein rectangles. Use precisely
    # the three chart orderings and outward midpoint subdivision from 230.
    e=np.array([-1.,0.,1.]);d=np.array([1.,-1.,1.])
    missing=[]
    for chart,keys in enumerate(((0,1,2,3,4,5),(3,1,4,0,2,5),(5,2,4,0,1,3))):
        a0,b,c,f,g,h=[mats[k][:,:,None,None] for k in keys]
        B=(a0+2*b*e[:,None]+2*c*e[None,:]+f*d[:,None]+2*g*(e[:,None]*e[None,:])+h*d[None,:]).lo
        queue=[(B[None],F(-1),F(1),F(-1),F(1))]
        for level in range(depth+1):
            next_queue=[]
            for net,x0,x1,y0,y1 in queue:
                if net.min(axis=(1,3,4)).max(axis=1)>3*p.MARGIN:
                    continue
                if level==depth:
                    missing.append((chart,x0,x1,y0,y1))
                    continue
                left,right=p.projective.halves(net,3)
                mx,my=(x0+x1)/2,(y0+y1)/2
                for netx,l,r in ((left,x0,mx),(right,mx,x1)):
                    bottom,top=p.projective.halves(netx,4)
                    next_queue.extend(((bottom,l,r,y0,my),(top,l,r,my,y1)))
            queue=next_queue
    return missing


def old_coverage(box):
    result=[]
    def verify(now):
        assert now==box and p.MARGIN==2**-12
        data=p.prepare(now)
        gram,linear=data[0]
        queue=[(F(0),F(1),0)]
        leaves=0;missing=[]
        while queue:
            l,h,depth=queue.pop()
            t=p.transfer(float((l+h)/2));normal=t@gram@t.T;rhs=t@linear
            bank=[]
            for ridge in (.025,.125,.002,2**-14):
                trial=normal.copy()
                ix=np.arange(6);trial[:,ix,ix]*=1+ridge
                dual=np.linalg.solve(trial,rhs)
                with patch.object(p.projective,'projective',lambda mats,depth:(bank.append(mats),0)):
                    p.projective_test(data,dual,(float(l),float(h)))
                if p.projective.projective(bank[-1],depth=7)[0]:
                    break
            else:
                if depth<9:
                    mid=(l+h)/2
                    queue.extend(((l,mid,depth+1),(mid,h,depth+1)))
                    continue
                mats=[cat([row[j] for row in bank],1) for j in range(6)]
                missing.extend((l,h,*r) for r in lost_charts(mats,7))
            leaves+=1
        result.append((leaves,missing))
        return True,1,1
    with patch.object(native.base.previous,'check_cell',verify):
        native.verify(a,(1,0,3,box))
    assert len(result)==1
    return result[0]


def rectangular_hull(missing):
    """Enclose the union in the finite monopole chart used by the affine test."""
    if not missing or any(row[2] != 0 for row in missing):
        raise ValueError("expected at least one residual cell in chart zero only")
    rho=(min(row[0] for row in missing),max(row[1] for row in missing))
    chart=tuple(fn(row[k] for row in missing)
                for fn,k in ((min,3),(max,4),(min,5),(max,6)))
    return rho,chart


OUTER_COUNTS = (
    (154,31196), (155,31379), (156,31374), (156,31302),
    (156,31288), (155,30236), (154,28874), (154,28546),
)


def outer_tile(i):
    xmid, xmax = F(6428747,1048576), F(3224715,524288)
    box = (xmid,xmax,F(i,64),F(i+1,64))
    result = native.verify(a,(1,0,3,box))
    assert result[:8] == (a,1,0,3,*box)
    curvature,nodes = OUTER_COUNTS[i]
    assert result[-5:] == (4,0,curvature,nodes,2)
    return i


def outer_half(workers):
    key = (1,0,3)
    expected = (F(50063,8192), F(3224715,524288), F(0), F(1,8))
    assert [t[3] for t in native.regions() if t[:3]==key] == [expected]
    assert (expected[0]+expected[1])/2 == F(6428747,1048576)
    assert 1 <= workers <= 8
    with ProcessPoolExecutor(workers) as pool:
        assert list(pool.map(outer_tile,range(8))) == list(range(8))
    print("All eight tiles of the outer x-half pass the original unweighted verifier.")


def doubled_box():
    x0,x1,y0,y1=terminal
    assert cell==(x0,x0+2*(x1-x0),y0,y0+2*(y1-y0))
    leaves,remaining=old_coverage(cell)
    assert leaves==43 and len(remaining)==3
    rho,chart=rectangular_hull(remaining)
    assert rho==(F(0),F(1,256))
    assert chart==(F(-1,4),F(-15,64),F(11,32),F(7,16))
    print("Unweighted cover:",leaves,"curvature leaves,",len(remaining),"residual chart cells.")
    for left,right,number,x0,x1,y0,y1 in remaining:
        print(f"  curvature [{left},{right}], chart {number}, [{x0},{x1}] x [{y0},{y1}]")
    subdivisions=max(4,ceil(256*max(chart[1]-chart[0],chart[3]-chart[2])))
    value=verify_weighted(cell,rho,chart,subdivisions)
    assert value>const(F(1,100)).hi
    print("Weighted work defect > 1/100 on the residual hull of the doubled box.")



if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--outer-half",action="store_true",
                        help="replay the eight unweighted tiles in the outer half of forward (1,0,3)")
    parser.add_argument("--jobs",type=int,default=4,help="workers for --outer-half")
    args=parser.parse_args()
    moment.w.wall.verify_constants()
    if args.outer_half:
        outer_half(args.jobs)
    else:
        doubled_box()
