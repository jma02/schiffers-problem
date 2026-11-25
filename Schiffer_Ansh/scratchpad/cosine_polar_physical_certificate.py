"""Certified one-column polarization for two strictly nested, off-center balls."""
from math import factorial, prod
from pathlib import Path
import os
import sys

here = Path(__file__).resolve().parent
scratch = next(p for p in (here,*here.parents) if (p/"gaussian-beam-nested-ovals.py").is_file())
sys.path.insert(0,os.environ.get("SCHIFFER_FLINT",str(scratch.parent/".publication/beam-validation-deps")))
from flint import acb, arb, ctx

ctx.prec = 192
ii = acb(0,1)
N = 20
M = 40


def product(p,q):
    out = [acb(0) for _ in range(len(p)+len(q)-1)]
    for i,v in enumerate(p):
        for j,w in enumerate(q):
            out[i+j] += v*w
    return out


def ball_pattern(radius):
    """Legendre partial wave sum, returned in ascending powers of s=ω·d."""
    x = arb(radius)
    prev, pol = [],[arb(1)]
    out = [acb(0) for _ in range(N)]
    absolute_bound = arb(0)
    for ell in range(N):
        q = arb(ell)+arb(1)/2
        # The sqrt(pi/(2x)) prefix cancels in this ratio.
        j, y = x.bessel_j(q),x.bessel_y(q)
        coefficient = ii*(2*ell+1)*j/acb(j,y)
        absolute_bound += abs(coefficient)
        for n,v in enumerate(pol):
            out[n] += v*coefficient
        new = [arb(0)]+[(2*ell+1)*v/(ell+1) for v in pol]
        for n,v in enumerate(prev):
            new[n] -= ell*v/(ell+1)
        prev,pol = pol,new
    first = x**(2*N+1)/prod(range(1,2*N,2))**2
    tail = first/(1-(x/(2*N+1))**2)
    assert tail < arb("1e-22") and absolute_bound < 30
    return out


def reflect(p):
    return [(-1)**j*v for j,v in enumerate(p)]


def average(p,phase):
    """Integral of p(s)*exp(i*phase*s) on [-1,1], including Taylor error."""
    reservoir = sum(map(abs,p))
    root = arb(phase)
    tail = 2*reservoir*abs(root).exp()*abs(root)**(M+1)/factorial(M+1)
    out = acb(0)
    power = acb(1)
    for j in range(M+1):
        out += power*sum(2*p[n]/(j+n+1) for n in range(j%2,len(p),2))
        power *= ii*root/(j+1)
    return out+acb(arb(0,tail.upper()),arb(0,tail.upper()))


def verify(outer,inner,shift):
    a,b = ball_pattern(outer),ball_pattern(inner)
    ar,br = reflect(a),reflect(b)
    ac = [v.conjugate() for v in a]
    h = arb(shift)
    u = (ii*h).exp()
    pi = arb.pi()
    trace = (-4*pi*(sum(a)-sum(b))+4*pi*ii*(
             average(product(a,ac),0)-u*average(product(b,ac),-h))).real
    z = -4*pi*(sum(ar)-u*u*sum(br))-2*pi*ii*(
        average(product(a,ar),0)+u*u*average(product(b,br),0)
        -2*u*average(product(b,ar),-h))
    # Both exact patterns are within eta=1e-22 of the polynomials, bounded
    # by 30+eta on [-1,1]. Differences of the four products cost at most
    # 4*(60+eta)*eta inside an integral of length two. Far point errors
    # are at most 2*eta, and all prefactors are bounded by 4*pi.
    err = arb(0,arb("1e-17"))
    trace += err
    z += acb(err,err)
    eigen = ((trace-abs(z))/2,(trace+abs(z))/2)
    print("radii",outer,inner,"offset",shift,"eigenvalues",*(x.str(13) for x in eigen))
    if (outer,inner,shift) == ("3","1.5","1.25"):
        g11,g22,g12 = (trace+z.real)/2,(trace-z.real)/2,z.imag/2
        for ell,leg in enumerate(([arb(1)],[arb(0),arb(1)])):
            norm = 2*pi*((2*ell+1)/(4*pi)).sqrt()
            moment = -(ii**ell)*norm*(average(product(a,leg),0)
                                      -u*average(product(b,leg),-h))
            # Two tails, integral length 2, |P_ell|<=1, norm<4.
            moment += acb(err,err)
            nu = arb(ell)+arb(1)/2
            w = -arb(3).bessel_y(nu)/arb(3).bessel_j(nu)
            g11 -= w*moment.real**2
            g22 -= w*moment.imag**2
            g12 -= w*moment.real*moment.imag
        root = ((g11-g22)**2+4*g12**2).sqrt()
        fixed = ((g11+g22-root)/2,(g11+g22+root)/2)
        print("after orders 0 and 1",*(x.str(13) for x in fixed))
        assert fixed[0] > 1
    return eigen


if __name__ == "__main__":
    lo,hi = verify("3","1.5","1.25")
    assert arb("-4.26") < lo < arb("-4.24") and hi > 40
    lo,hi = verify("3.5","1.3","0")
    assert arb("-1.71") < lo < arb("-1.70") and hi > 69
