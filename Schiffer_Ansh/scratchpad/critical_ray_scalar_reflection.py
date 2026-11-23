"""Independent 1D Riemann-integral reconstruction at the cubic critical ray.

Generate low-degree finite trial polynomials for a separate verification.
The nonzero values printed by this script are numerical.
"""
import json
from pathlib import Path
import sys
import numpy as np
from numpy.polynomial import chebyshev as cheb, legendre
from laurent_real_characteristic_path import m


HERE=Path(__file__).resolve().parent
TRIAL=next(p/"soft-cubic-mfs448-trial.json" for p in [HERE,*HERE.parents]
           if (p/"soft-cubic-mfs448-trial.json").is_file())


def entire_one(x):
    # d/dx sum(x^j/(j!)^2) = sum(x^j/(j! (j+1)!)).
    value=np.ones_like(x,dtype=complex)
    term=value.copy()
    for j in range(1,32):
        term*=x/(j*(j+1))
        value+=term
    return value


def trial_axes(z,z0,src,coef):
    # Expand H0 at the real point |kr|. The recursion uses the real Bessel
    # ODE and taylor terms normalized to the actual complex displacement.
    radius=16*np.sqrt((z[:,None]-src)*(z0-src).conj())
    r=abs(radius)
    delta=radius-r
    v=m.bessel_real("j0",r)+1j*m.bessel_real("y0",r)
    v1=-delta*(m.bessel_real("j1",r)+1j*m.bessel_real("y1",r))
    total=v+v1
    old=np.zeros_like(v)
    scaled=delta/r
    d2=delta**2
    for j in range(100):
        new=-(scaled*(j+1)**2*v1+d2*v+scaled*d2*old)/((j+2)*(j+1))
        total+=new
        old,v,v1=v,v1,new
    return np.exp(8j*(z+z0.conjugate()))-.25j*(total@coef)


def build(degree):
    data=json.loads(TRIAL.read_text())
    def unwrap(arr):
        return np.array([complex(float.fromhex(a),float.fromhex(b)) for a,b in arr])
    src=unwrap(data["sources"])
    coef=unwrap(data["coefficients"])
    outer,_=m.geometry(16)
    tc=.6742554918109668+.07812339696010268j
    T=-np.log(abs(tc))
    direction=tc/abs(tc)
    def coord(v,sign):
        w=direction*np.exp(sign*T*v)
        return outer.f(w),T*w*outer.fp(w)
    N=degree+1
    t=np.cos(np.pi*np.arange(N)/(N-1))
    v=(1+t)/2
    u0,w0=legendre.leggauss(max(N,36))
    u0=(1+u0)/2
    gw=v[:,None]*w0/2
    u=v[:,None]*u0
    z0=coord(0,1)[0]
    zp=coord(v,1)[0]-z0
    zm=z0-coord(v,-1)[0]
    zun,zup=coord(u,1)
    zun-=z0
    zu0,zum=coord(u,-1)
    zu0=z0-zu0
    phi=cheb.chebvander(t,degree)
    pu=cheb.chebvander(2*u-1,degree)
    def integrator(x,y,xd,yd,xprime,yprime,scale):
        ak=scale*gw*xprime*y[:,None]*entire_one(scale*(x[:,None]-xd)*y[:,None])
        bk=scale*gw*yprime*x[:,None]*entire_one(scale*(y[:,None]-yd)*x[:,None])
        return np.einsum("ij,ijn->in",ak,pu),np.einsum("ij,ijn->in",bk,pu)
    am,bm=integrator(zp,zm.conj(),zun,zu0.conj(),zup,zum.conj(),64)
    # Conjugating the geometry swaps the independent characteristic, keeping
    # the complex trial coefficients unchanged.
    left=trial_axes(z0+zp,z0,src,coef)
    right=trial_axes((z0+zp).conj(),z0.conjugate(),src.conj(),coef)
    ap=np.linalg.solve(phi,left-left[-1])
    aq=np.linalg.solve(phi,right-right[-1])
    bp=np.linalg.solve(phi+bm,-(phi+am)@ap)
    bq=np.linalg.solve(phi+bm.conj(),-(phi+am.conj())@aq)
    fm,gm=integrator(zm,zm.conj(),zu0,zu0.conj(),zum,zum.conj(),-64)
    native=(phi+fm)@bq+(phi+gm)@bp
    c=np.linalg.solve(phi,native-native[-1])
    return T,(ap,aq,bp,bq,c)


if __name__=="__main__":
    degree=int(sys.argv[1]) if len(sys.argv)>1 else 48
    T,vecs=build(degree)
    t=np.linspace(-1,1,401)
    n=cheb.chebval(t,vecs[-1])
    quotient=2*n[1:]/((t[1:]+1)*T)
    print("min |U/s|, tip U/(-s), initial U/(-s)",
          min(abs(quotient)),-quotient[-1],-2*cheb.chebval(-1,cheb.chebder(vecs[-1]))/T)
    print("largest last 4 coefficient moduli",
          [max(abs(c[-4:])) for c in vecs])
    if len(sys.argv)>2:
        Path(sys.argv[2]).write_text(json.dumps(
            {"basis":"T_n(2 s/T - 1)", "A_left,A_right,B_left,B_right,U":[
              [[float(z.real).hex(),float(z.imag).hex()] for z in row] for row in vecs]}))
