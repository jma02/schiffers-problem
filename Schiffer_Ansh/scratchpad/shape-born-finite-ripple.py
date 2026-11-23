"""Validate the physical low harmonics of a finite ripple via shape Taylor order 10."""

from math import comb,factorial
from pathlib import Path
import sys

for parent in Path(__file__).resolve().parents:
    dep=parent/".publication"/"beam-validation-deps"
    if dep.is_dir():
        sys.path.insert(0,str(dep))
        break
from flint import acb,arb,ctx

ctx.prec=256
one=arb(1)
ii=acb(0,1)
M,N,P=16,32,10
eps=arb(".001")
phase=(ii*arb(".43")).exp()
top=N+(P+1)*M+P+3


def basis(r):
    j=[r.bessel_j(m) for m in range(top+1)]
    # For a very high order, outward Y recurrence is stable on the tiny
    # positive real interval. Its interval extension bounds every derivative.
    y=[r.bessel_y(0),r.bessel_y(1)]
    for m in range(1,top):
        y.append(2*m*y[-1]/r-y[-2])
    return j,[acb(v,w) for v,w in zip(j,y)]


def derivative(seq,m,t):
    val=0
    for i in range(t+1):
        n=m-t+2*i
        sign=-1 if n<0 and n%2 else 1
        val+=(-1)**i*comb(t,i)*sign*seq[abs(n)]
    return val/2**t


def main():
    j,h=basis(one)
    jr,hr=basis(arb(1,eps.upper()))
    q=[-2*ii*(ii**(m%4))/(arb.pi()*h[m]) for m in range(top+1)]
    base={n:-(ii**(abs(n)%4))*j[abs(n)]/h[abs(n)] for n in range(-N,N+1)}
    fields=[base]
    # Each dictionary after order zero contains OUTGOING coefficients.
    for order in range(1,P+1):
        g={}
        for earlier in range(order):
            t=order-earlier
            for n,b in fields[earlier].items():
                m=abs(n)
                dn=b*derivative(h,m,t)
                if earlier==0:
                    dn+=(ii**(m%4))*derivative(j,m,t)
                for p in range(t+1):
                    v=t-2*p
                    idx=n+M*v
                    val=dn/factorial(t)*(eps/2)**t*comb(t,p)*phase**v
                    g[idx]=g.get(idx,0)-val
        fields.append({n:v/h[abs(n)] for n,v in g.items()})
    residual=2*((1+eps)/2)**(N+1)/arb.fac_ui(N+1)/(1-(1+eps)/(2*(N+2)))
    for earlier,row in enumerate(fields):
        t=P+1-earlier
        size=sum(abs(b)*abs(derivative(hr,abs(n),t)) for n,b in row.items())
        if earlier==0:
            size+=sum(abs(derivative(jr,abs(n),t)) for n in row)
        residual+=eps**t*size/factorial(t)
    # Reciprocal conormal estimate on this positive radial graph.
    vel=((1+eps)**2+(M*eps)**2).sqrt()
    support=(1-eps)**2/vel
    native_gain=2*(2*arb.pi()*vel/support)*(one/4+4*(1+eps)**2).sqrt()/4
    err=native_gain*residual
    # In an outgoing row n only incident orders m=n (mod M) can occur.
    # Rotation leaves the diagonal term fixed. A normalized regular
    # adjoint mode is an average of unit plane waves, so the reciprocal
    # integral bounds all other entries by gain * ((1+eps)/2)^|m|/|m|!.
    beta=(1+eps)/2
    def rotated_error(n):
        first=M-n
        return 4*native_gain*beta**first/arb.fac_ui(first)/(1-beta/(first+1))
    errors=[err+rotated_error(n) for n in (0,1)]
    out=[sum(row.get(n,0) for row in fields) for n in (0,1)]
    normalized=[h[n]/q[n]*(out[n]-base[n]) for n in (0,1)]
    Q=normalized[1]-normalized[0]
    lambdas=[derivative(h,m,1)/h[m] for m in range(M+2)]
    second=eps**2*(lambdas[M+1]+lambdas[M-1]-2*lambdas[M])/4
    uncertainty=sum(errors[n]*abs(h[n]/q[n]) for n in (0,1))
    print("Native per-mode error and normalized error",err.upper(),uncertainty.upper())
    print("Additional rotation uncertainty in modes 0,1",*[rotated_error(n).upper() for n in (0,1)])
    print("Linear mean-radius subtraction: true center and quadratic prediction",Q,second)
    print("Raw relative deviation",((abs(Q-second)+uncertainty)/abs(second)).upper())
    # Match the disk's order-zero response first. Use a monotone local
    # real coordinate Re[H0(1)/q0 * (b0(r)-b0(1))] to bracket its radius.
    def disk(r,n):
        jj=r.bessel_j(n)
        return -(ii**(n%4))*jj/acb(jj,r.bessel_y(n))
    def coord(r):
        return (h[0]/q[0]*(disk(r,0)-base[0])).real
    lo,hi=0.,.001
    for _ in range(50):
        mid=(lo+hi)/2
        test=coord(1+arb(mid))-normalized[0].real
        if test>0:
            lo=mid
        else:
            hi=mid
    # Verify the root bracket explicitly even allowing the far residual.
    lo=arb(lo)-arb("1e-14")
    hi=arb(hi)+arb("1e-14")
    allowed=abs(h[0]/q[0])*errors[0]
    assert coord(1+lo)>normalized[0].real+allowed
    assert coord(1+hi)<normalized[0].real-allowed
    check_r=arb(1,arb(".01").upper())
    hk=acb(check_r.bessel_j(0),check_r.bessel_y(0))
    ds=h[0]/q[0]*2*ii/(arb.pi()*check_r*hk**2)
    assert ds.real < -arb(".9")
    disk_interval=arb((lo+hi)/2,((hi-lo)/2).upper())+1
    adjusted=h[1]/q[1]*(out[1]-disk(disk_interval,1))
    adjusted_err=abs(h[1]/q[1])*errors[1]
    print("Equivalent disk radius shift",disk_interval-1)
    print("Nonlinear radius-adjusted residual",adjusted,"relative to quadratic",adjusted/second)
    relative=(abs(adjusted-second)+adjusted_err)/abs(second)
    print("Uniform relative power discrepancy, all orientations",relative.upper())
    assert relative<arb(".0015")
    assert adjusted.real-adjusted_err>arb("7.45e-11")


if __name__=="__main__":
    main()
