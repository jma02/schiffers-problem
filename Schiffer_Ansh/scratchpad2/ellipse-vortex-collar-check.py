"""Certify the fixed 2:1 ellipse field in confocal coordinates at k=6.851763375."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json
import sys

import numpy as np


ROOT = next(p for p in Path(__file__).resolve().parents
            if (p / "scratchpad2" / "ellipse-gradient-transfer-coeffs.json").is_file())
bundled = ROOT / ".publication" / "beam-validation-deps"
if bundled.is_dir():
    sys.path.insert(0, str(bundled))
from flint import acb, arb, ctx


ctx.prec = 320
SOURCES = json.loads((ROOT/"scratchpad2"/"ellipse-gradient-transfer-coeffs.json").read_text())
ROWS = np.array([[float.fromhex(s) for s in row] for row in SOURCES["rows"]])
SX, SY, GRE, GIM = ROWS.T
WEIGHTS = GRE+1j*GIM
K = arb(SOURCES["k_numerator"])/SOURCES["k_denominator"]
PI = arb.pi()
DEGREE, SCALE_U, SCALE_T = 11, 128, 512
LEFT, RIGHT = -5, 6
SAMPLE_ERROR = 1e-6


def analytic_bounds():
    source_axis = arb(".71")
    major = (3*source_axis+1/source_axis)/4
    minor = (3*source_axis-1/source_axis)/4
    assert all((arb(x)/major)**2+(arb(y)/minor)**2 < 1 for x,y in zip(SX,SY))
    assert sum(abs(acb(re,im)) for re,im in zip(GRE,GIM)) < 60
    # On either pure Cauchy circle of radius 1/8, allow an additional 1/100
    # in u to treat the wall-normalized field as an integral of T_u.
    delta = arb(1)/8+arb(1)/100
    beta = source_axis*arb(".05").exp()
    rel = beta*(delta.exp()-1)/(1-beta)
    angle = delta+2*rel.asin()
    gap = (3*arb("-.05").exp()+arb(".05").exp())/4-major
    re_z = K*angle.cos()*(-delta).exp()*(1-rel)**2*gap
    im_z = K*(3*arb("2.30").exp()+arb(".05").exp())/4*(delta.exp()-1)
    assert re_z > arb(".08") and im_z < 8 and angle < PI/2
    bound = im_z.exp()+15*(2*im_z.exp()+2/(PI*re_z))
    assert bound < 100000
    assert arb(1)/SCALE_U*6 < arb(".05")
    assert arb(9)/4+arb(1)/SCALE_U*6 < arb("2.30")


def incidence_tolerance():
    def transfer(f0,f1,f2):
        length,delta=2*PI,arb(1)/32
        pressure=length.sqrt()*(2*(4+arb(2).sqrt())*f1+30*f0)
        m0=7*length*f0+length.sqrt()*pressure
        m1=294*length*f0+7*length.sqrt()*pressure
        barrier=delta-8*delta**2
        a=(m0+f0)/barrier+(49*f0+11*f1+4*f2)/10
        gradient=max((a+2*f1).upper(),m1.upper())/(1-25*delta**2)
        return m0,pressure,a,f0+a*barrier,gradient
    m0,pressure,a,field,gradient=transfer(arb(7),arb(56),arb(497))
    assert m0<5438 and pressure<2047 and a<232590
    assert field<5460 and gradient<238526
    assert arb("2.14")*(gradient+7*(1+7*arb("2.14")))<511000
    arc=arb(2)/10**7
    assert 511000*arc<arb(".12694") and 5511*arc<arb(".17467")
    assert arb(".989289123")+5438*arc<1
    m0,_,_,field,gradient=transfer(arb(62),arb(1300),arb(51000))
    assert m0<102862 and field<103505 and gradient<4526662
    assert arb("2.14")*(gradient+2100)<9700000
    alpha,xi=arb(1)/10**7,arb(5)/10**9
    assert 511000*alpha+9700000*xi+arb("1e-7")<arb(".12695")
    assert 5511*alpha+104000*xi+arb("1e-9")<arb(".17468")
    assert 15*(2/(PI*arb("6.8")*24)).sqrt()<arb(".938")
    assert arb(".989289122")+(102862+780)*xi+5438*alpha+arb("1e-9")<1


def interp_bounds():
    # Exact central-cardinal Lebesgue and chord-comparison weights, bounded
    # on [0,1] in the Bernstein basis after an exact two-way subdivision.
    def multiply(p,a,b):
        out=[F(0)]*(len(p)+1)
        for i,v in enumerate(p):
            out[i]+=a*v
            out[i+1]+=b*v
        return out
    out=[]
    for i in range(LEFT,RIGHT+1):
        p=[F(1)]
        for j in range(LEFT,RIGHT+1):
            if j!=i:
                p=multiply(p,F(-j,i-j),F(1,i-j))
        middle=sum(v*F(1,2)**k for k,v in enumerate(p))
        out.append([v*(1 if middle>0 else -1) for v in p])
    def bound(weights):
        poly=[sum(w*p[j] for w,p in zip(weights,out)) for j in range(DEGREE+1)]
        bern=[sum(poly[j]*F(comb(i,j),comb(DEGREE,j)) for j in range(i+1))
              for i in range(DEGREE+1)]
        levels=[bern]
        while len(levels[-1])>1:
            v=levels[-1]
            levels.append([(a+b)/2 for a,b in zip(v,v[1:])])
        return max(r[0] for r in levels), max(r[-1] for r in levels)
    assert max(bound([1]*12)) < 2
    assert max(bound([F(j*(j-1),2) for j in range(LEFT,RIGHT+1)])) < 2
    product=arb(1)
    for j in range(6):
        product*=arb(j+.5)**2
    remainders=[]
    for mass in (arb(10)**7,arb(10)**5):
        # F-IuIt F = (F-Iu F)+Iu(F-It F); ||Iu|| < 2.
        e=mass*product*((arb(8)/SCALE_U)**12+2*(8*PI/SCALE_T)**12)
        remainders.append(float(e.upper())+1e-10)
    return remainders


def real_tables():
    # Interval-Hankel seeds. Degree-10 real Taylor polynomials, step 1/64.
    pitch=64
    last=72*pitch
    tab=np.empty((12,last+1),dtype=complex)
    for i in range(32,last+1):
        x=arb(i)/pitch
        h=[acb(x.bessel_j(j),x.bessel_y(j)) for j in (0,1)]
        coeff=[h[0],-h[1]]
        for n in range(10):
            coeff.append(-((n+1)**2*coeff[-1]+x*coeff[n]+(coeff[n-1] if n else 0))
                         /(x*(n+1)*(n+2)))
        for n,c in enumerate(coeff):
            v=complex(c)
            assert abs(c-acb(v.real,v.imag))/pitch**n < arb("2e-14")
            tab[n,i]=v
    x=arb(1)/2
    h=[abs(acb(x.bessel_j(n),x.bessel_y(n))) for n in range(14)]
    assert h[1]<2 and h[2]<6
    assert max(h[11],h[12])/(pitch**11*factorial(11)) < arb("1e-12")
    assert sum(h[n]/(pitch**n*factorial(n)) for n in range(11)) < 3
    assert sum(h[n+1]/(pitch**n*factorial(n)) for n in range(11)) < 3
    def complex_mid(value):
        mid=complex(value)
        assert abs(value-acb(mid.real,mid.imag)) < arb("2e-15")
        return mid
    expbase=np.array([complex_mid(acb(0,arb(i)/pitch).exp()) for i in range(-last,last+1)])

    def kernel(z,derivative=False):
        i=np.floor(z*pitch).astype(np.int64)
        assert i.min()>=32 and i.max()<last
        d=z-i/pitch
        if derivative:
            v=11*tab[11,i]
            for j in range(10,0,-1):
                v=v*d+j*tab[j,i]
        else:
            v=tab[10,i]
            for j in range(9,-1,-1):
                v=v*d+tab[j,i]
        return v

    def plane(z):
        i=np.floor(z*pitch).astype(np.int64)
        assert i.min()>=-last and i.max()<last
        d=1j*(z-i/pitch)
        v=np.full(z.shape,1/factorial(7),dtype=complex)
        for j in range(6,-1,-1):
            v=v*d+1/factorial(j)
        return expbase[i+last]*v

    return kernel,plane


def grid(kernel,plane):
    def real_mid(value):
        mid=float(value)
        assert abs(value-arb(mid)) < arb("2e-15")
        return mid
    angles=[PI*j/SCALE_T for j in range(LEFT,SCALE_T+RIGHT+1)]
    co=np.array([real_mid(x.cos()) for x in angles])
    si=np.array([real_mid(x.sin()) for x in angles])
    k=real_mid(K)
    def row(i, derivative=False):
        scale=(arb(i)/SCALE_U).exp()
        a=real_mid((3*scale+1/scale)/4)
        b=real_mid((3*scale-1/scale)/4)
        x,y=a*co,b*si
        dx=x[:,None]-SX
        dy=y[:,None]-SY
        r=np.sqrt(dx*dx+dy*dy)
        value=plane(k*x)
        if not derivative:
            return value+(.25j*kernel(k*r))@WEIGHTS
        nx,ny=b*co,a*si
        rate=(dx*nx[:,None]+dy*ny[:,None])/r
        return 1j*k*nx*value+(.25j*k*kernel(k*r,True)*rate)@WEIGHTS
    wall=row(0)
    inside=[]
    for i in range(LEFT,SCALE_U+RIGHT+1):
        inside.append(row(0,True) if i==0 else (row(i)-wall)*SCALE_U/i)
    outside=[row(i) for i in range(SCALE_U+LEFT,int(2.25*SCALE_U)+RIGHT+1)]
    return np.stack(inside),np.stack(outside)


def window_max(a,p,q):
    view=np.lib.stride_tricks.sliding_window_view(a,(p,q))
    return view.max(axis=(-1,-2))


def check(field, remainder, label):
    # Pure central second differences bound the difference between the
    # two tensor interpolation rules. The finite differences here cover
    # each needed 12 by 12 stencil. Both orders of telescoping are valid.
    d2u=window_max(abs(np.diff(field,n=2,axis=0)),10,12)
    d2t=window_max(abs(np.diff(field,n=2,axis=1)),12,10)
    error=remainder+np.minimum(4*d2u+2*d2t,2*d2u+4*d2t)+30*SAMPLE_ERROR
    n,m=error.shape
    corners=[field[5+i:5+i+n,5+j:5+j+m] for i in (0,1) for j in (0,1)]
    phase=sum(corners)
    assert abs(field).max()<100 and abs(phase).min()>.1
    lower=np.minimum.reduce([(v*phase.conj()).real for v in corners])/(abs(phase)+1e-12)
    margin=np.min(lower-error)
    print(label, "boxes",n*m,"remainder",remainder,
          "certified projected margin",margin,flush=True)
    assert margin > (.12695 if label=="wall-normalized" else .17468)


if __name__=="__main__":
    analytic_bounds()
    incidence_tolerance()
    remainders=interp_bounds()
    print("Cauchy remainders",remainders,flush=True)
    near,outer=grid(*real_tables())
    check(near,remainders[0],"wall-normalized")
    check(outer,remainders[1],"ordinary")
