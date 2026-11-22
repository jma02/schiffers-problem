"""Certify a two-harmonic quadratic power reading for actual smooth star-shaped walls."""

from math import comb
from pathlib import Path
import sys

for parent in Path(__file__).resolve().parents:
    bundle=parent/".publication"/"beam-validation-deps"
    if bundle.is_dir():
        sys.path.insert(0,str(bundle))
        break
from flint import acb,arb,ctx

ctx.prec=336
M,N=32,72
eps=arb("1e-16")
shift=M*eps**2
delta=eps+shift
one=arb(1)
r=arb(1,delta.upper())
ii=acb(0,1)


def modes(x,maxn):
    return ([x.bessel_j(n) for n in range(maxn+1)],
            [acb(x.bessel_j(n),x.bessel_y(n)) for n in range(maxn+1)])


def der(seq,n,p):
    def value(m):
        return seq[abs(m)]*(-1 if m<0 and m%2 else 1)
    return sum((-1)**j*comb(p,j)*value(n-p+2*j) for j in range(p+1))/2**p


j0,h0=modes(one,N+2*M+4)
jr,hr=modes(r,N+2*M+4)
lam=[der(h0,n,1)/h0[n] for n in range(N+2*M+2)]
q={n:-2*ii*(ii**(abs(n)%4))/(arb.pi()*h0[abs(n)]) for n in range(-N,N+1)}


def spread(data):
    # Coefficientwise envelope of (s+eps*cos(M theta+phi)) times data.
    lo,hi=min(data),max(data)
    return {n:shift*data.get(n,0)+eps*(data.get(n-M,0)+data.get(n+M,0))/2
            for n in range(lo-M,hi+M+1)}


def main():
    amp={n:abs(a) for n,a in q.items()}
    b1=spread(amp)
    b2=spread({n:(abs(lam[abs(n)])+one/2)*v for n,v in b1.items()})
    base=sum(abs(der(jr,abs(n),3))+abs(j0[abs(n)]*der(hr,abs(n),3)/h0[abs(n)])
             for n in q)
    grad1=sum(v*abs(der(hr,abs(n),2)/h0[abs(n)]) for n,v in b1.items())
    grad2=sum(v*abs(der(hr,abs(n),1)/h0[abs(n)]) for n,v in b2.items())
    incident_tail=2*((1+delta)/2)**(N+1)/arb.fac_ui(N+1)/(1-(1+delta)/(2*(N+2)))
    residual=delta**3*base/6+delta**2*grad1/2+delta*grad2+incident_tail
    # The tested walls obey radius<1.001, radial graph speed<1.001 and
    # support>.999. The ordinary star-shaped reciprocal plane multiplier
    # bounds one normalized far reading by 50 times the supremum residual.
    assert 1+delta<arb("1.001")
    speed=((1+delta)**2+(M*eps)**2).sqrt()
    assert speed<arb("1.001") and (1-delta)**2/speed>arb(".999")
    assert 2*(2*arb.pi()*speed/arb(".999"))*(one/4+4*arb("1.001")**2).sqrt()<50
    error=residual*50/4*sum(abs(h0[n]/q[n]) for n in (0,1))
    # Budget the linear corrugation, s², s eps and second harmonic aliases.
    for n in (0,1):
        def signed_sum(offset):
            return sum(abs(q[n+j*offset]/q[n]) for j in (-1,1))
        error+=eps*signed_sum(M)/2
        error+=shift**2*abs(lam[n]+one/2)
        for j in (-1,1):
            b=n+j*M
            error+=shift*eps/2*abs(q[b]/q[n])*abs(lam[n]+lam[abs(b)]+1)
            error+=eps**2/4*abs(q[n+2*j*M]/q[n])*abs(lam[abs(b)]+one/2)
    slope=(lam[M+1]+lam[M-1]-2*lam[M])/4
    target=eps**2*slope
    print("quadratic slope, predicted physical observable:",slope,target,flush=True)
    print("wall residual bound, normalized data error, relative error:",
          residual.upper(),error.upper(),(error/abs(target)).upper(),flush=True)
    assert slope.real>arb("8e-6") and error/abs(target)<arb(".0001")


if __name__=="__main__":
    main()
