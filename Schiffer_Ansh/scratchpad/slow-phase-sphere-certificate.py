"""Outward-rounded slow-phase source mass in 2 <= r <= 6 for the 3D soft sphere."""

from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import comb, factorial, prod
from pathlib import Path
import sys

import numpy as np


def interval_library():
    here = Path(__file__).resolve()
    directories = [here.parent,here.parents[2],here.parent.parent/'geometry',here.parent/'.worktrees'/'geometry']
    names = ['hard_shell_annulus_certificate.py','hard-shell-annulus-certificate.py']
    candidates = [base/name for base in directories for name in names]
    src = next(p for p in candidates if p.is_file())
    spec = spec_from_file_location('outward_interval', src)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


iv = interval_library()
B, low, up, PI = iv.Box, iv.lower, iv.upper, iv.PI
L = 58


def trig(x):
    midpoint = (x.lo + x.hi)*.5
    spread = up(np.maximum(midpoint-x.lo,x.hi-midpoint))
    q = np.rint(midpoint/(np.pi/2)).astype(np.int64)
    z = B(midpoint)-q*(PI/2) if np.ndim(q) == 0 else B(midpoint)-B(q)*(PI/2)
    assert np.max(np.maximum(abs(z.lo),abs(z.hi))) < .79
    z2 = z.square()
    s,c = B(1),B(1)
    for j in range(10,0,-1):
        s = 1 - z2*s/((2*j)*(2*j+1))
        c = 1 - z2*c/((2*j-1)*(2*j))
    s,c = (z*s).widen(2e-22),c.widen(2e-22)
    options = [(s,c),(c,-s),(-s,-c),(-c,s)]
    def choose(j):
        return B(np.choose(q%4,[o[j].lo for o in options]),
                 np.choose(q%4,[o[j].hi for o in options])).widen(spread)
    return choose(0),choose(1)


def spherical_bessel(r):
    s,c = trig(r)
    y = [-c/r, -c/r.square()-s/r]
    for l in range(1,L+2):
        y.append((2*l+1)*y[l]/r-y[l-1])
    j=[]
    base=B(1)
    rr=r.square()
    for l in range(L+3):
        val=B(1)
        for m in range(30,0,-1):
            val=1-rr*val/(2*m*(2*l+2*m+1))
        # The next term, divided by base, is bounded by 6^62/63!.
        assert Q(6**62,prod(range(1,64))) < Q(1,10**35)
        j.append(base*val.widen(1e-35))
        base=base*r/(2*l+3)
    return j,y


def columns(items):
    return B(np.stack([x.lo for x in items],axis=-1),
             np.stack([x.hi for x in items],axis=-1))


def rows(items):
    return B(np.stack([x.lo for x in items]),np.stack([x.hi for x in items]))


def product(a,b):
    # Each dot product has at most 59 terms. The 1e-12 slacks dominate
    # gamma_(2*59+4) for binary64 and all final positive matrix additions.
    am,bm=(a.lo+a.hi)/2,(b.lo+b.hi)/2
    ar=up(np.maximum(am-a.lo,a.hi-am))
    br=up(np.maximum(bm-b.lo,b.hi-bm))
    center=am@bm
    bound=abs(am)@br+ar@abs(bm)+ar@br
    scale=up(abs(am)+ar)@up(abs(bm)+br)
    return B(center).widen(up((bound+1e-12*scale+1e-290)*(1+1e-12)))


def radial_coefficients(r):
    ja,ya=spherical_bessel(B(6))
    jr,yr=spherical_bessel(r)
    re,im,red,imd=[],[],[],[]
    for l in range(L+1):
        denom=ja[l].square()+ya[l].square()
        x,y=(2*l+1)*ja[l]/denom,-(2*l+1)*ya[l]/denom
        # Multiply by i^(l+1) and by j_l(r)y_l(6)-j_l(6)y_l(r).
        phases=[(x,y),(-y,x),(-x,-y),(y,-x)]
        x,y=phases[(l+1)%4]
        g=jr[l]*ya[l]-ja[l]*yr[l]
        gp=l*g/r-(jr[l+1]*ya[l]-ja[l]*yr[l+1])
        re.append(x*g); im.append(y*g)
        red.append(x*gp); imd.append(y*gp)

    # For all l>=L+1, -y_(l+1)(6) >= (2l+1)(-y_l(6))/12;
    # ratios are >=1 initially and then inductively by the recurrence.
    m=L+1
    assert float(ya[m].hi) < float(ya[m-1].lo) < -1
    lower_y=Q(float(-ya[m].hi))
    df=prod(range(1,2*m+2,2))
    reg=2*Q((2*m+1)*6**m,df)
    scat=reg*200000*Q(prod(range(1,2*m,2)),2**(m+1))/lower_y
    # The bound for |h_l(r)| is e^12 (2l-1)!!/r^(l+1), from its
    # reverse polynomial coefficient ratios <=2r/(l-j). Derivatives
    # cost <=1+(l+1)/2 radially and <=l/2 tangentially. The tails,
    # even after this factor, have successive ratio below one half.
    assert Q(36,2*m+1)*Q(m+4,m+3)<Q(1,2)
    assert 2*(m+4)*(reg+scat) < Q(1,10**13)
    return columns(re),columns(im),columns(red),columns(imd)


def radial_jets(a,da,r):
    rr=B(r.lo[:,None],r.hi[:,None])
    ll=B(np.arange(L+1)*np.arange(1,L+2))
    q=ll/rr.square()-1
    dd=q*a-2*da/rr
    d3=(q+2/rr.square())*da-2*dd/rr-2*ll*a/(rr*rr.square())
    d4=(q+4/rr.square())*dd-2*d3/rr-(4*ll+4)*da/(rr*rr.square())+6*ll*a/rr.square().square()
    return [a,da,dd,d3,d4]


def angular_jets(theta):
    ss,cc=[],[]
    for m in range(L+1):
        sn,cs=trig(theta*m)
        ss.append(sn)
        cc.append(cs)
    polys=[[] for _ in range(4)]
    for l in range(L+1):
        sums=[B(np.zeros_like(theta.lo)) for _ in range(4)]
        for j in range(l//2+1):
            m=l-2*j
            w=Q(comb(2*j,j)*comb(2*(l-j),l-j),4**l)*(2 if m else 1)
            wt=B(low(float(w)),up(float(w)))
            terms=(cc[m],-m*ss[m],-m*m*cc[m],m**3*ss[m])
            for p in range(4):
                sums[p]=sums[p]+wt*terms[p]
        for p in range(4):
            polys[p].append(sums[p])
    return [rows(p) for p in polys]


def magnitude(box):
    return np.maximum(abs(box.lo),abs(box.hi))


def jet_boxes(r,theta):
    rm=B((r.lo+r.hi)/2)
    tm=B((theta.lo+theta.hi)/2)
    dr=float(up(np.max(magnitude(r-rm))))
    dt=float(up(np.max(magnitude(theta-tm))))
    angles=angular_jets(tm)
    rc,ic,drc,dic=radial_coefficients(rm)
    rw,iw,drw,diw=radial_coefficients(r)
    result=[]
    for values,derivs,wide,wderiv in [(rc,drc,rw,drw),(ic,dic,iw,diw)]:
        center=radial_jets(values,derivs,rm)
        full=radial_jets(wide,wderiv,r)
        jets={(i,j):product(center[i],angles[j]) for i in range(4) for j in range(4-i)}
        approximations=[]
        for start_i,start_j in [(0,0),(1,0),(0,1)]:
            error=np.zeros_like(jets[(0,0)].lo)
            for n in (1,2,3):
                for p in range(n+1):
                    q=n-p
                    i,j=p+start_i,q+start_j
                    if n<3:
                        scale=magnitude(jets[(i,j)])
                    else:
                        scale=(magnitude(full[i])@(np.arange(L+1,dtype=float)**j))[:,None]
                    error+=scale*(dr**p*dt**q/(factorial(p)*factorial(q)))
            enclosure=jets[(start_i,start_j)].widen(up((error+1e-290)*(1+1e-12)))
            if start_j:
                enclosure=enclosure/B(r.lo[:,None],r.hi[:,None])
            approximations.append(enclosure.widen(1e-13))
        result.extend(approximations)
    return result


def certificate(nr,nt):
    # Use dyadic r subdivisions, rational theta/pi subdivisions.
    r=2+B(4)*B(np.arange(nr),np.arange(1,nr+1))/nr
    theta=PI*B(np.arange(nt),np.arange(1,nt+1))/nt
    u,ur,ut,v,vr,vt=jet_boxes(r,theta)
    mag2=(u.square()+v.square()).hi
    current=(u*vr-v*ur).square()+(u*vt-v*ut).square()
    kinetic=low(np.maximum(0,current.lo)/up(mag2*mag2))
    density=up(up(np.sqrt(mag2))*np.maximum(0,up(1-kinetic)))
    sin,_=trig(theta)
    term=up(up(density*r.square().hi[:,None])*sin.hi[None,:])
    # All terms positive. A pessimistic gamma_N overhead applies to
    # any numpy summation strategy including straight sequential addition.
    assert nr*nt*np.finfo(float).eps < 1e-6
    mass=up(np.sum(term)*(1+2e-6))
    if len(sys.argv)>3:
        print(np.array([np.sum(part)*4*np.pi/(nr*nt*24) for part in np.array_split(term,8)]))
    return float((B(mass)*4*PI/(nr*nt*24)).hi)


if __name__=='__main__':
    nr=int(sys.argv[1]) if len(sys.argv)>1 else 320
    nt=int(sys.argv[2]) if len(sys.argv)>2 else 640
    bound=certificate(nr,nt)
    if (nr,nt)==(320,640):
        assert bound<0.557
    print(f'{nr} radial cells x {nt} polar cells; mass ratio upper bound {bound:.10g}')
