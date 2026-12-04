"""Enclose the entire soft trilobe exterior at k=8, reversed axial incidence."""

import json
import math
import sys
from functools import lru_cache
from pathlib import Path

try:
    from flint import arb, acb, ctx
except ModuleNotFoundError:
    for parent in Path(__file__).resolve().parents:
        local = parent / '.publication' / 'beam-validation-deps'
        if local.is_dir():
            sys.path.insert(0, str(local))
            break
    from flint import arb, acb, ctx


ctx.prec = 180
pi, ii = arb.pi(), acb(0, 1)
t = arb(3)/25
obj = json.loads(Path(__file__).with_name('trilobe-incidence-coeffs.json').read_text())
coef = [(1-t)**n * sum((-1)**m * acb(float.fromhex(x),float.fromhex(y))
        for m,(x,y) in enumerate(zip(re,im)))
        for n,(re,im) in enumerate(zip(obj['cos_re'],obj['cos_im']))]
nmax = len(coef)-1


def hankels(x,extra=0):
    h = [acb(x.bessel_j(j),x.bessel_y(j)) for j in (0,1)]
    tx = 2/x
    for i in range(1,nmax+extra):
        h.append((i*tx)*h[-1]-h[-2])
    return h


base = hankels(arb(8))
cc = [v/h for v,h in zip(coef,base)]


@lru_cache(maxsize=None)
def cosines(y):
    theta = pi*y
    return tuple((n*theta).cos() for n in range(nmax+1))


def pressure_on(r,c,order=0,h=None):
    inc = (-8*ii*r*c[1]).exp()
    if h is None:
        h = hankels(8*r,order)
    if order==1:
        return -8*ii*c[1]*inc + sum(z*cos*(n/r*v-8*hp)
             for n,(z,cos,v,hp) in enumerate(zip(cc,c,h,h[1:])))
    return inc + sum(z*v*cos for z,v,cos in zip(cc,h,c))


def residual_bounds():
    worst = arb(0)
    for j in range(1153):
        angle = pi*j/1152
        c = [(n*angle).cos() for n in range(nmax+1)]
        r = 1+t*c[3]
        worst = worst.max(abs(pressure_on(r,c)))
    eta = t*(arb(3)/2).cosh()
    q = 8*(1-eta)
    B = [2*(8*eta).exp()+2/(pi*q)]*2
    for n in range(1,nmax):
        B.append((2*n/q)*B[-1]+B[-2])
    M = (8*(1+eta)*(arb(1)/2).cosh()).exp()+sum(abs(z)*b*(arb(n)/2).cosh() for n,(z,b) in enumerate(zip(cc,B)))
    ratio = (-arb(1)/2).exp()
    tails = [2*M*326**j*ratio**326/(1-ratio*(arb(327)/326)**j) for j in range(3)]
    f = [3*325**j*(worst+tails[0])+tails[j] for j in range(3)]
    A = 2443*f[0]+349*f[1]+arb(331)/1000*f[2]
    eps = 32*f[0]+arb(8).sqrt()/2*(67*f[0]+13*f[1])
    print('Wall residual, derivative collar and free errors',worst.str(7),A.str(7),eps.str(7),flush=True)
    assert A < arb(1)/100000 and eps < arb(1)/1000000
    return A,eps


def coefficients(rmin):
    h = [abs(v) for v in hankels(8*rmin,3)]
    def D(j,l):
        return sum(abs(z)*n**l*4**j*sum(math.comb(j,i)*h[abs(n-j+2*i)] for i in range(j+1)) for n,z in enumerate(cc))
    return D


def estimates():
    D = coefficients(1-t)
    def U(j,l):
        # Only used for near-wall r <= 1.62, and theta derivatives through 2.
        phase = arb(8)*arb(162)/100
        inc = 8**j*[1, j+phase, j*j+2*j*phase+phase+phase**2][l]
        return D(j,l)+inc
    rp,rpp = 3*t,9*t
    near = U(3,0)/3,U(1,2)+2*rp*U(2,1)+rp**2*U(3,0)+rpp*U(2,0)
    mid = U(2,0),U(0,2)+2*rp*U(1,1)+rp**2*U(2,0)+rpp*U(1,0)
    D = coefficients(arb(11)/8)
    far = D(2,0),D(0,2)
    print('Second derivative majorants',[(v.str(5),w.str(5)) for v,w in (near,mid,far)],flush=True)
    return {'near':near,'mid':mid,'far':far}


@lru_cache(maxsize=None)
def wall(y):
    c = cosines(y)
    r = 1+t*c[3]
    h = hankels(8*r,1)
    return r,pressure_on(r,c,h=h),pressure_on(r,c,1,h=h)


@lru_cache(maxsize=None)
def far_radial(x):
    return tuple(z*h for z,h in zip(cc,hankels(8*arb(x))))


@lru_cache(maxsize=90000)
def sample(x,y,kind):
    c = cosines(y)
    if kind=='far':
        z = sum(v*cn for v,cn in zip(far_radial(x),c))
        return z+(-8*ii*arb(x)*c[1]).exp(),abs(z)
    r,p,q = wall(y)
    if x==0:
        assert kind=='near'
        return q,0
    z = pressure_on(r+arb(x),c)
    return ((z-p)/arb(x) if kind=='near' else z),0


def verify():
    A,eps = residual_bounds()
    bounds = estimates()
    def box(x0,x1,y0,y1,kind,depth=0):
        vals = [sample(x,y,kind) for x in (x0,x1) for y in (y0,y1)]
        ex,ey = (arb(x1-x0)**2/8, (pi*arb(y1-y0))**2/8)
        b,c = bounds[kind]
        tol = (A if kind=='near' else eps) + arb(1)/1000000
        if kind=='far':
            if all(s + b*ex+c*ey+tol<1 for z,s in vals):
                return 1
            b,c = b+64,c+8*arb(x1)+64*arb(x1)**2
        err = b*ex+c*ey+tol
        phase = sum((z for z,s in vals),acb(0)).conjugate()
        if all((phase*z).real>abs(phase)*err for z,s in vals):
            return 1
        assert depth<45,(kind,x0,x1,y0,y1,vals[0][0])
        if b*ex>c*ey:
            m=(x0+x1)/2
            return box(x0,m,y0,y1,kind,depth+1)+box(m,x1,y0,y1,kind,depth+1)
        m=(y0+y1)/2
        return box(x0,x1,y0,m,kind,depth+1)+box(x0,x1,m,y1,kind,depth+1)

    # Dyadic h band division: near barrier remains valid only through .1;
    # start the free-Green bound at 3/32 using 8h/sigma > .5.
    for kind,x0,x1 in [('near',0.,.09375),('mid',.09375,.5)]:
        count=box(x0,x1,0.,1.,kind)
        print(kind,'rectangles',count,flush=True)
    # Lowest possible rho+.5=.88+.5=1.38, larger than 11/8.
    count=0
    for i in range(11,128):
        count+=box(i/8,(i+1)/8,0.,1.,'far')
    assert sum(abs(v) for v in far_radial(16))+eps+arb(1)/1000000<1
    print('far rectangles',count,'and uniform tail from r=16. All fluid values are nonzero.',flush=True)


if __name__=='__main__':
    verify()
