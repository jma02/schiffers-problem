"""One-wave forward/backscatter normal sensitivities on a reference soft sphere."""

from itertools import combinations
from pathlib import Path
import argparse
import math
import runpy

import numpy as np

scratch = next(p for p in Path(__file__).resolve().parents
               if (p / "tapered-born-spherical-check.py").is_file())
sphere = runpy.run_path(str(scratch / "tapered-born-spherical-check.py"))
arb, acb, ctx = (sphere[name] for name in ("arb", "acb", "ctx"))


def coefficients(x, depth):
    i = acb(0, 1)
    return [-i*(2*l+1)*i**l/(x*sphere["outgoing_and_regular"](x, l)[0])
            for l in range(depth+1)]


def pilot(x):
    ctx.prec = 256
    t = np.linspace(-1., 1., 4097)
    c = np.array([complex(z) for z in coefficients(arb(x), 36)])
    q = np.polynomial.legendre.legval(t, c)
    products = np.stack([q*q[::-1], q*q])
    spans = []
    for values in products:
        p = np.sort(np.angle(values))
        gap = np.diff(np.r_[p, p[0]+2*np.pi])
        largest = np.argmax(gap)
        width = 2*np.pi-gap[largest]
        center = (p[(largest+1)%len(p)] + width/2)%(2*np.pi)
        spans.append((round(width, 4),round(center, 4)))
    print("kR",x,"minimum |Rq|",abs(q).min(),"sector widths,centers",spans)
    sites = np.arange(0, len(t), 256)
    v = np.array([products[0].real, products[0].imag,
                  products[1].real, products[1].imag,
                  np.ones(len(t))]).T[sites]
    idx = np.asarray(list(combinations(range(len(sites)), 5)))
    mats = v[idx].transpose(0, 2, 1)
    ok = abs(np.linalg.det(mats)) > 1e-12
    if np.any(ok):
        tgt = np.broadcast_to(np.array([0.,0.,0.,0.,1.]),
                              (np.sum(ok),5))[...,None]
        sol = np.linalg.solve(mats[ok],tgt).squeeze(-1)
        best = np.argmax(np.min(sol,axis=1))
        print("best five latitudes",t[sites[idx[ok][best]]],
              "barycentric",sol[best])


def conj(z):
    return z.conjugate()


def tail(x, n, j=0, dx=0):
    # Conservative l^(2j) bounds for Legendre derivatives j=0,1,2.
    # Once |h_l| increases by two successive orders, recurrence makes
    # the remaining majorant terms decrease geometrically.
    l = n+1
    h = sphere["outgoing_and_regular"](x,l)[0]
    prev = sphere["outgoing_and_regular"](x,l-1)[0]
    assert abs(h) > abs(prev)
    ratio = arb(2*l+3)/(2*l+1)*((arb(l+1)/l)**(2*j+dx))/((2*l+1)/x-1)
    assert ratio < arb(".5")
    extra = ((3*l+2)/x+1) if dx else 1
    return 2*(2*l+1)*l**(2*j)*extra/(x*abs(h))


def legendre_monomials(n):
    p,q = [arb(1)],[arb(0),arb(1)]
    values = [p,q]
    for l in range(1,n):
        v = [arb(0)]+[(2*l+1)*u/(l+1) for u in q]
        for m,w in enumerate(p):
            v[m] -= l*w/(l+1)
        values.append(v)
        p,q=q,v
    return values


def addcoef(u,v):
    return [sum(row[j]*u[i] for i,row in enumerate(v) if j < len(row))
            for j in range(len(v))]


def prodcoeff(u,v):
    return [sum(u[a]*v[m-a] for a in range(max(0,m-len(v)+1),min(m+1,len(u))))
            for m in range(len(u)+len(v)-1)]


def evalpoly(c,t):
    y=c[-1]
    for u in c[-2::-1]:
        y=y*t+u
    return y


def with_error(z,e):
    return z+acb(arb(0,e),arb(0,e))


def sensitivity(x,kind):
    n=29
    c=coefficients(x,n)
    center_c=coefficients(x.mid(),n)
    cp=[]
    for l in range(n+1):
        h=sphere["outgoing_and_regular"](x,l)[0]
        hp=sphere["outgoing_and_regular"](x,l+1)[0]
        cp.append(c[l]*(hp/h-(l+1)/x))
    mon=legendre_monomials(n)
    q=addcoef(center_c,mon)
    other=[(-1)**j*z if kind=="forward" else z for j,z in enumerate(q)]
    product=prodcoeff(q,other)
    if kind=="forward":
        product=product[::2]
    t0,t1,t2,tx=(tail(x,n,j,dx) for j,dx in ((0,0),(1,0),(2,0),(0,1)))
    t0+=x.rad()*sum(abs(v) for v in cp)
    t1+=x.rad()*sum(abs(v)*l*l for l,v in enumerate(cp))
    t2+=x.rad()*sum(abs(v)*l**4 for l,v in enumerate(cp))
    b0=sum(abs(v) for v in center_c)
    b1=sum(abs(v)*l*l for l,v in enumerate(center_c))
    b2=sum(abs(v)*l**4 for l,v in enumerate(center_c))
    bx=sum(abs(v) for v in cp)
    err0=2*b0*t0+t0*t0
    errx=2*(b0*tx+bx*t0+tx*t0)
    # The actual forward error is even in t. Its t² derivative is
    # bounded by half the supremum of its t second derivative.
    errt=(b2*t0+b0*t2+2*b1*t1+t0*t2+t1*t1 if kind=="forward" else
          2*(b1*t0+b0*t1+t0*t1))
    dt=[j*product[j] for j in range(1,len(product))]
    def product_x(s):
        t=s.sqrt() if kind=="forward" else s
        v=[evalpoly(row,t) for row in mon]
        w=[((-1)**j*u if kind=="forward" else u) for j,u in enumerate(v)]
        d=lambda p,z:sum(a*b for a,b in zip(p,z))
        return with_error(d(cp,v)*d(c,w)+d(c,v)*d(cp,w),errx)
    return (lambda t:with_error(evalpoly(product,t),err0),
            lambda t:with_error(evalpoly(dt,t),errt),
            product_x)


def sign_transition(kind,low,high):
    lo,hi=arb(low),arb(high)
    start=0 if kind=="forward" else -1
    mid,x=(lo+hi)/2,arb((lo+hi)/2,(hi-lo)/2)
    Q,Qt,Qx=sensitivity(x,kind)
    endpoints=[arb(start),arb(1)]
    a,b=[Q(t) for t in endpoints]
    ax,bx=[Qx(t) for t in endpoints]
    assert (conj(a)*b).real < 0
    assert (conj(ax)*b+conj(a)*bx).imag < 0
    for xx,sgn in ((lo,1),(hi,-1)):
        v,_,_=sensitivity(xx,kind)
        assert sgn*(conj(v(endpoints[0]))*v(endpoints[1])).imag>0
    # Each interval stays in the open hemisphere of its left endpoint,
    # fixing a unique unwrapped argument increment throughout that cell.
    cells=1024
    phase=arb(0)
    minimum=arb(10000)
    for j in range(cells):
        t=arb(start)+(1-start)*arb(j)/cells
        step=arb(1-start)/cells
        I=arb(t+step/2,step/2)
        v,w=Q(I),Qt(I)
        lower=(conj(v)*w).imag
        assert lower>0
        minimum=minimum.min(lower)
        left,right=Q(t),Q(t+step)
        assert (conj(left)*v).real>0
        if j==0: qm,_,_=sensitivity(mid,kind)
        phase+=(conj(qm(t))*qm(t+step)).arg()
    assert arb(3)<phase<arb("3.3")
    print(kind,"transition",low,high,"min angular numerator",float(minimum.lower()),
          "midpoint phase",float(phase))


def joint_failure():
    from flint import arb_mat
    x=arb(4)
    c=coefficients(x,29)
    poly=addcoef(c,legendre_monomials(29))
    sites=[arb(n)/8 for n in (-8,-5,-2,0,8)]
    def q(t): return with_error(evalpoly(poly,t),tail(x,29))
    pairs=[(q(t)*q(-t),q(t)**2) for t in sites]
    matrix=arb_mat([[z[a].real if j==0 else z[a].imag for z in pairs]
                    for a in (0,1) for j in (0,1)]+[[1]*5])
    weights=matrix.solve(arb_mat([[0],[0],[0],[0],[1]]))
    assert all(weights[j,0] > arb(".10") for j in range(5))
    print("forward and backscatter joint convex coefficients",
          [float(weights[j,0]) for j in range(5)])


def capacity_weight(depth):
    from flint import acb_mat
    x=arb(4)
    n=max(29,depth)
    c=coefficients(x,n)
    mon=legendre_monomials(n)
    qp=addcoef(c,mon)
    angles=[(2*j+1)*arb.pi()/(2*depth+2) for j in range(depth+1)]
    nodes=[a.cos() for a in angles]
    # Polynomial interpolating the reciprocal of the finite conormal.
    matrix=acb_mat([[evalpoly(mon[l],t) for l in range(depth+1)] for t in nodes])
    rhs=acb_mat([[1/evalpoly(qp,t)] for t in nodes])
    values=matrix.solve(rhs)
    coeff=[values[l,0] for l in range(depth+1)]
    wp=addcoef(coeff,mon[:depth+1])
    residual=prodcoeff(qp,wp)
    residual[0]-=1
    m=len(residual)
    fine=[(2*j+1)*arb.pi()/(2*m) for j in range(m)]
    samples=[evalpoly(residual,a.cos()) for a in fine]
    uniform=sum(abs(sum(z*(a*j).cos() for a,z in zip(fine,samples)))*
                (1 if j==0 else 2)/m for j in range(m))
    uniform+=tail(x,n)*sum(abs(z) for z in coeff)
    gain=sum((2*j+1)*abs(z/c[j])**2 for j,z in enumerate(coeff)).sqrt()
    print("capacity receiver",depth,"relative error",float(uniform.upper()),
          "L2 mean-one angular gain",float(gain.upper()))
    return uniform,gain


def real_capacity_pilot(depth,ridge,publish=False):
    x=arb(4)
    n=max(29,depth)
    c=coefficients(x,n)
    ca=np.array([complex(z) for z in c])
    t=np.cos(np.pi*(np.arange(400)+.5)/400)
    q=np.polynomial.legendre.legval(t,ca)
    l=np.arange(depth+1)
    # Columns correspond to orthonormal mean-area angular receiver weights.
    basis=np.polynomial.legendre.legvander(t,depth)*((-1)**l*ca[l]/np.sqrt(2*l+1))
    sa=q[:,None]*basis
    matrix=np.concatenate((sa.real,-sa.imag),axis=1)/np.sqrt(len(t))
    rr=np.linalg.lstsq(np.vstack([matrix,ridge*np.eye(2*len(l))]),
                       np.r_[np.ones(len(t))/np.sqrt(len(t)),np.zeros(2*len(l))],
                       rcond=None)[0]
    rr=np.round(rr,6)
    # Freeze selected real and imaginary coefficients on the 10^-6 lattice.
    raw=[(int(round(rr[j]*10**6)),int(round(rr[j+len(l)]*10**6))) for j in l]
    if publish: print("fixed real-reading weights",raw)
    return real_capacity_check(raw)


def real_capacity_check(raw):
    x=arb(4)
    depth=len(raw)-1
    n=max(29,depth)
    c=coefficients(x,n)
    weights=[acb(a,b)/10**6 for a,b in raw]
    gain=sum(abs(w)**2 for w in weights).sqrt()
    mon=legendre_monomials(n)
    qc=addcoef(c,mon)
    wc=[(-1)**j*w*c[j]/arb(2*j+1).sqrt() for j,w in enumerate(weights)]
    residual=[z.real for z in prodcoeff(qc,addcoef(wc,mon[:depth+1]))]
    residual[0]-=1
    m=len(residual)
    angles=[(2*j+1)*arb.pi()/(2*m) for j in range(m)]
    samples=[evalpoly(residual,a.cos()) for a in angles]
    error=sum(abs(sum(z*(a*j).cos() for a,z in zip(angles,samples)))*
              (1 if j==0 else 2)/m for j in range(m))+tail(x,n)*sum(abs(z) for z in wc)
    print("real capacity calibration",depth,"error",float(error.upper()),
          "gain",float(gain.upper()))
    return raw,error,gain


def positive_band(kind,upper):
    n=18
    mon=legendre_monomials(n)
    if kind=="back":
        # Shift latitude t=2u-1 for Bernstein enclosure on [0,1].
        mon=[[2**r*sum(a[j]*math.comb(j,r)*(-1)**(j-r)
                     for j in range(r,len(a))) for r in range(len(a))] for a in mon]
    degree=2*n if kind=="back" else n
    bv=[[arb(math.comb(j,h))/math.comb(degree,h) for h in range(j+1)]
        for j in range(degree+1)]
    def passes(lo,hi):
        center=(lo+hi)/2
        x=arb(center,(hi-lo)/2)
        cs=coefficients(center,n)
        varying=coefficients(x,n)
        if not all(z.is_finite() for z in varying): return False
        try:
            change=tail(x,n)
        except AssertionError:
            return False
        change+=sum(abs(a-b) for a,b in zip(cs,varying))
        error=change*(2*sum(abs(z) for z in cs)+change)
        a=addcoef(cs,mon)
        other=a if kind=="back" else [(-1)**j*z for j,z in enumerate(a)]
        product=prodcoeff(a,other)
        if kind=="forward":product=product[::2]
        u,v=product[0],sum(product)
        direction=(u/abs(u)+v/abs(v))
        direction=conj(direction)/abs(direction)
        projected=[(direction*z).real for z in product]
        return all(sum(a*b for a,b in zip(projected,row))>error for row in bv)
    count=0
    stack=[(arb(".05"),arb(upper))]
    while stack:
        lo,hi=stack.pop()
        if hi-lo<arb(".005"):
            if passes(lo,hi):
                count+=1
                continue
            assert hi-lo>arb("1e-11"),(kind,lo,hi)
        mid=(lo+hi)/2
        stack.extend([(lo,mid),(mid,hi)])
    print("positive sector from .05 through",upper,kind,"verified radius cells",count)


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--scan",nargs="+",default=[])
    parser.add_argument("--check",action="store_true")
    parser.add_argument("--positive-bands",action="store_true")
    args=parser.parse_args()
    for x in args.scan:
        pilot(x)
    if args.check:
        ctx.prec=320
        joint_failure()
        sign_transition("forward","3.53959","3.53961")
        sign_transition("back",".30325",".30340")
        for kind,lo,hi,t in (("forward","3.53960024557","3.53960024559",0),
                             ("back",".30328097954",".30328097956",-1)):
            for xx,sgn in ((lo,1),(hi,-1)):
                q,_,_=sensitivity(arb(xx),kind)
                assert sgn*(conj(q(arb(t)))*q(arb(1))).imag > 0
            print("narrowed transition",kind,lo,hi)
        assert capacity_weight(12)[0] < arb(".59")
        assert capacity_weight(40)[0] < arb(".01")
        _,error,gain=real_capacity_check([
            (144356,-136288), (115749,-257676), (415550,-28544),
            (934820,-29252), (1119801,29735), (977488,317832),
            (624910,567567), (237440,561449), (3993,339712), (-34978,103817)])
        assert error < arb(".000004113") and gain<arb("2.166")
    if args.positive_bands:
        ctx.prec=320
        positive_band("back",".30325")
        positive_band("forward","3.53959")
