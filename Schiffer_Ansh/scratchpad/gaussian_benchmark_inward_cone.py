"""Certify the three Hadamard moments of strictly inward benchmark perturbations."""
import importlib.util
from pathlib import Path
import sys

import numpy as np

from gaussian_location_free_disk_bound import acb, arb, ctx, count, weights

ctx.prec=160
for parent in Path(__file__).resolve().parents:
    path=parent/"gaussian-beam-certified-ovals.py"
    if path.exists():
        break
else:
    raise FileNotFoundError("Place the original oval verifier in a parent directory.")
sys.path.insert(0,str(parent))
spec=importlib.util.spec_from_file_location("certified_oval",path)
ref=importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)
ctx.prec=160

ns, grid = 256, 1536
ratio, strip = arb(".88"),arb(".038")
marks = (36,50,108)
pi=arb.pi()
ii=acb(0,1)


def proposals():
    curve,_=ref.model.geometry(16)
    omega=np.exp(1j*ref.model.directions(count))
    raw=np.exp(36*(omega.real-1))
    w=raw/raw.sum()
    z=curve.frame(ref.model.directions(2*ns))[0]
    src=.88*curve.frame(ref.model.directions(ns))[0]
    p=curve.f(np.exp(2.12j))
    incoming=np.stack([np.exp(16j*z.real),ref.model.beam(z,p,16,omega,w),
                       np.exp(-16j*z.real)],axis=1)
    d=16*abs(z[:,None]-src)
    phi=.25*(-ref.model.bessel_real("y0",d)+1j*ref.model.bessel_real("j0",d))
    fit=np.linalg.lstsq(phi,incoming,rcond=2e-14)[0]
    return [[acb(float(v.real),float(v.imag)) for v in row] for row in fit]


def main():
    curve=ref.ExactCurve(("0","0"),"2", ((".32",".22"),(".16",".85"),(".045","-.41")))
    curve.geometry(2048,arb("1.50"),arb("2.53"),arb("2.78"))
    p=curve.frame(arb("2.12"))[0]
    directions=[ref.radial(2*pi*j/count) for j in range(count)]
    src=[ratio*curve.frame(2*pi*j/ns)[0] for j in range(ns)]
    coeff=proposals()
    mass=max(sum(abs(row[l]) for row in coeff).abs_upper() for l in range(3))
    assert mass<3000

    # Real distances >= (1-.88)*1.5 = .18. Both analytic coordinate
    # lifts move by B. The normalized factors lie in D(1,B/r);
    # convexity of its logarithm keeps their geometric mean in the disk.
    speed=2*strip.exp()+sum(j*abs(a)*(j*strip).exp() for j,a in enumerate(curve.terms,1))
    B=strip*speed
    disp=16*B
    assert arb("2.88")-disp>1
    assert sum(t*t for t in [arb(2).bessel_j(0),arb(2).bessel_j(1),
                             arb(2).bessel_y(0),arb(2).bessel_y(1)])<1
    hankel=(2*disp).exp()
    # Normal-times-speed and tangent have the same upper bound. The
    # unrestricted complex numerator in either distance derivative is
    # bounded by speed*(d+B); its denominator is >=d-disp/16.
    grad_dist=speed*(arb(".18")+B)/(arb(".18")-disp/16)
    sup0=(16*B).exp()+mass*hankel/4
    sup1=16*speed*(16*B).exp()+4*mass*hankel*grad_dist
    assert sup0<arb("4e4") and sup1<arb("1e7")
    moments=[[acb(0) for _ in marks] for _ in range(2)]
    sums=[[arb(0) for _ in range(3)] for _ in range(3)]
    for n in range(grid):
        theta=2*pi*n/grid
        z,normal=curve.frame(theta)
        tangent=ii*normal
        I=ref.radial(16*z.real)
        beams=[w*ref.radial(-16*((z-p)*v.conjugate()).real) for w,v in zip(weights,directions)]
        vals=[I,sum(beams),I.conjugate()]
        tang=[16*ii*tangent.real*I,-16*ii*sum(b*(tangent*v.conjugate()).real for b,v in zip(beams,directions)),
              -16*ii*tangent.real*I.conjugate()]
        normals=[16*ii*normal.real*I,-16*ii*sum(b*(normal*v.conjugate()).real for b,v in zip(beams,directions)),
                 -16*ii*normal.real*I.conjugate()]
        for point,row in zip(src,coeff):
            dz=z-point
            r=abs(dz)
            x=16*r
            # The real radial energy bound gives |H'_0|<=1 and
            # |H'_1|<=1+1/x<2. Evaluating at an exact midpoint avoids
            # dependency loss inside a Bessel series at an uncertain x.
            point_x=x.mid()
            widen=arb(0,(2*x.rad()).abs_upper())
            error=acb(widen,widen)
            phi=(acb(-point_x.bessel_y(0),point_x.bessel_j(0))+error)/4
            grad=4*(acb(point_x.bessel_y(1),-point_x.bessel_j(1))+error)/r
            tp=grad*(dz*tangent.conjugate()).real
            np_=grad*(dz*normal.conjugate()).real
            for l,c in enumerate(row):
                vals[l]-=c*phi
                tang[l]-=c*tp
                normals[l]-=c*np_
        for l in range(3):
            for j,value in enumerate((vals[l],tang[l],normals[l])):
                sums[l][j]+=abs(value)**2
        for j,m in enumerate(marks):
            bump=((1+(theta-2*pi*m/384).cos())/2)**120
            for l in range(2):
                moments[l][j]+=bump*normals[0]*normals[l+1]
        if n % 1024 == 1023:
            print("Verified wall nodes",n+1,flush=True)

    # Squared RMS and product trapezoids are holomorphic after reflecting
    # the conjugated factor on the strip. Full-grid error for the mean
    # is <=2*strip_bound/(exp(grid*strip)-1).
    alias=2/((grid*strip).exp()-1)
    vmax,vmin=arb("2.78"),arb("1.2")
    hr,rmax=arb("1.50"),arb("2.53")
    eps,norm=[],[]
    for f,t,q in sums:
        f0=(2*pi*vmax*(f/grid+alias*sup0**2)).upper().sqrt()
        t0=(2*pi/vmin*(t/grid+alias*sup1**2)).upper().sqrt()
        norm.append((2*pi/vmin*(q/grid+alias*sup1**2)).upper().sqrt())
        Brel=(rmax*t0+41*f0)/hr.sqrt()
        eps.append((2*Brel+rmax.sqrt()*t0)/hr.sqrt())
    def moment_noise(l):
        return (vmax*(eps[0]*norm[l]+eps[l]*norm[0]+eps[0]*eps[l])+
                2*pi*alias*sup1**2*((1+strip.cosh())/2)**120)
    noise=moment_noise(1)
    approx=[2*pi*v/grid for v in moments[0]]
    # All signed edge distances have one sign. Moving each vertex by
    # at most noise shrinks its convex hull's support by at most noise.
    edges=[]
    for j,b in enumerate(approx):
        c=approx[(j+1)%3]
        edges.append((b.conjugate()*c).imag/abs(c-b))
    if all(e<0 for e in edges):
        edges=[-e for e in edges]
    print("Approximate moments",approx)
    print("Conormal errors, meridian norms",eps,norm)
    print("Common moment-error radius, oriented edge distances",noise,edges)
    assert noise<arb(".1")
    assert all(e>noise for e in edges)
    def complex_pad(r):
        w=arb(0,r.upper())
        return acb(w,w)
    vertices=[a+complex_pad(noise) for a in approx]
    raw=[(vertices[(j+1)%3].conjugate()*vertices[(j+2)%3]).imag for j in range(3)]
    barycentric=[v/sum(raw) for v in raw]
    forward=[2*pi*v/grid+complex_pad(moment_noise(2)) for v in moments[1]]
    extra=sum(v*w for v,w in zip(barycentric,forward))
    assert extra.real>arb("1.3")
    print("Normalized chain barycentric coordinates",barycentric)
    print("Forward conormal product on its tangent",extra)


if __name__=="__main__":
    main()
