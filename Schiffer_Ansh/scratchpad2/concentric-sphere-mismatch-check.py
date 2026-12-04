"""Strict radial local minimum of the genuine one-wave sphere mismatch.

Run with Python 3 and python-flint. The local bundled wheel is also supported.
At k=1 and r0=10, the normalized squared full-column discrepancy is
E(r)=sum_l (2l+1)|s_l(r)-s_l(10)|^2, s_l=-conj(r h_l)/(r h_l).
Any conventional far-field norm differs by a fixed positive scalar here.
"""
import sys
from math import prod
from pathlib import Path

try:
    from flint import acb, arb, ctx
except ModuleNotFoundError:
    root = next(p for p in Path(__file__).resolve().parents if (p/".publication").is_dir())
    sys.path.insert(0, str(root/".publication"/"beam-validation-deps"))
    from flint import acb, arb, ctx


def modes(r, count):
    u = acb(r.sin(), -r.cos())
    v = acb(r.sin()/r-r.cos(), -r.cos()/r-r.sin())
    for l in range(count):
        s = -u.conjugate()/u
        a = 1/abs(u)**2
        u_prime = (l+1)*u/r-v
        a_prime = -2*(u_prime*u.conjugate()).real*a*a
        s_prime = acb(0,-2)*s*a
        s_second = acb(0,-2)*(s_prime*a+s*a_prime)
        yield s, s_prime, s_second
        u, v = v,(2*l+3)*v/r-u


def sums(r, frozen):
    first, second = arb(0),arb(0)
    for l, ((s, sp, spp), old) in enumerate(zip(modes(r,len(frozen)),frozen)):
        first -= 2*(2*l+1)*(old.conjugate()*sp).real
        second -= 2*(2*l+1)*(old.conjugate()*spp).real
    return first,second


def certify():
    ctx.prec=240
    n=47
    lo=arb(1359698085)/10**8
    hi=arb(1359698091)/10**8
    mid=(lo+hi)/2
    frozen=[s for s,_,_ in modes(arb(10),n)]
    first_lo=sums(lo,frozen)[0]
    first_hi=sums(hi,frozen)[0]
    second_mid=sums(mid,frozen)[1]
    # Q_l=|r h_l|²=sum c_j r^(-2j), j=0..l, c_j>=0, c_0=1,
    # c_l=((2l-1)!!)^2. Its coefficients satisfy c_(j+1)/c_j =
    # (2j+1)(l(l+1)-j(j+1))/(2j+2) by the spherical radial ODE.
    # For a=1/Q: a<=1, |a'|<=a(2l/r), |a''|<=a(12l²+2l)/r².
    rmin,rmax=arb(13),arb(14)
    start=(2*n+1)*(8+8*n/rmin)*(rmax**n/prod(range(1,2*n,2)))**2
    ratio=(arb(2*n+3)/(2*n+1))*(1+1/(n+rmin))*(rmax/(2*n+1))**2
    tail=start/(1-ratio)
    assert ratio < 1 and tail < arb("1e-30")
    # This bounds either derivative tail since |s'|=2a and
    # |s''|<=a(4+4l/r). The Lipschitz constant only concerns finite modes:
    # differentiate s'=-2i s a twice and use the a,a',a'' estimates above.
    lipschitz=sum((2*l+1)*(16+48*l/rmin+4*(12*l*l+2*l)/rmin**2)
                  for l in range(n))
    error=tail+lipschitz*(hi-lo)/2
    assert first_lo+tail<0<first_hi-tail
    assert second_mid-error>285 and second_mid+error<286
    print("E'(lower), E'(upper), each with tail below 1e-30:",first_lo,first_hi)
    print("Uniform bracket: 285 < E'' < 286")
    print("The l=0 term is positive since the radius gap is strictly between pi and 2*pi.")


if __name__=="__main__":
    certify()
