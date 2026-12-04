"""Rigorous field winding for the fixed three-lobed wall t=.12, k=8.

Requires python-flint and the accompanying dyadic Hankel coefficients.
"""

import json
import sys
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

try:
    from flint import arb, acb, ctx
except ModuleNotFoundError:
    for parent in Path(__file__).resolve().parents:
        bundled = parent / '.publication' / 'beam-validation-deps'
        if bundled.is_dir():
            sys.path.insert(0, str(bundled))
            break
    from flint import arb, acb, ctx


ctx.prec = 200
data = json.loads(Path(__file__).with_name('trilobe-pressure-coeffs.json').read_text())
degree = data['degree']


def a(rational):
    f = Fraction(rational)
    return arb(f.numerator) / f.denominator


def sequence(x):
    result = [acb(x.bessel_j(i), x.bessel_y(i)) for i in (0, 1)]
    for i in range(1, degree):
        result.append((2*i/x)*result[-1] - result[-2])
    return result


at_eight = sequence(arb(8))
assert abs(at_eight[1]) < 2*abs(at_eight[0])
coef = []
for n in range(degree+1):
    h = sum(acb(float.fromhex(re[n]), float.fromhex(im[n]))
            for re, im in zip(data['real'], data['imag']))
    coef.append(a('0.88')**n*h)


@lru_cache(None)
def radii(r):
    h = sequence(8*a(r))
    return [coef[n]*z/at_eight[n] for n,z in enumerate(h)]


@lru_cache(None)
def angles(theta):
    return [(a(theta)*n).cos() for n in range(degree+1)]


@lru_cache(None)
def value(r, theta):
    cos = angles(theta)
    return acb(0,8*a(r)*cos[1]).exp() + sum(v*c for v,c in zip(radii(r),cos))


def verify():
    # The same frozen trial also has a separate parameter-uniform proof. This
    # verifier certifies its residual at the fixed endpoint independently.
    # It uses the established .5-strip theta envelope and 325-mode cutoff.
    total_nodes = 2304
    worst = arb(0)
    for j in range(total_nodes//2+1):
        theta = 2*arb.pi()*j/total_nodes
        r = 1 + a('.12')*(3*theta).cos()
        hs = sequence(8*r)
        t = acb(0,8*r*theta.cos()).exp()
        t += sum(c*h*(n*theta).cos()/h0 for n,(c,h,h0) in enumerate(zip(coef,hs,at_eight)))
        worst = worst.max(abs(t))
    assert worst < a('.000000012')

    # Explicit pure-theta strip envelope at this single t. Schlaefli gives
    # H_0,H_1 bound at any complex z=8(1+.12 cos(3 theta)).
    eta = a('.12')*a('1.5').cosh()
    q = 8*(1-eta)
    B = [2*(8*eta).exp()+2/(arb.pi()*q)]*2
    for n in range(1,degree):
        B.append((2*n/q)*B[-1]+B[-2])
    M = (8*(1+eta)*a('.5').cosh()).exp()
    M += sum(abs(c/h0)*bn*(a('.5')*n).cosh() for n,(c,h0,bn) in enumerate(zip(coef,at_eight,B)))
    ratio = (-a('.5')).exp()
    tail0 = 2*M*ratio**326/(1-ratio)
    tail1 = 2*M*ratio**326*(326/(1-ratio)+ratio/(1-ratio)**2)
    f0 = 3*(worst+tail0)+tail0
    f1 = 3*325*(worst+tail0)+tail1
    # L <= 2pi sqrt(1.13²+.39²) < 8 and ||q_error||_2 <=67F0+13F1.
    # Throughout our disk-sector, r>=1.20, whereas the obstacle is in B_1.12.
    # H0,H1 <2 at 8*dist >= .64 by monotone cylindrical-wave energy.
    small = a('.5')
    energy = sum(abs(acb(small.bessel_j(m),small.bessel_y(m)))**2 for m in (0,1))
    assert energy < 4
    eps = 32*f0 + a('.5')*arb(8).sqrt()*(67*f0+13*f1)
    assert eps < a('.0003')

    lo,hi = Fraction('1.20'),Fraction('1.42')
    left,right = Fraction('2.94'),Fraction('3.13')
    dr = 8+16*abs(coef[0])+sum((8+n)*abs(coef[n]) for n in range(1,degree+1))
    dt = 8*a(hi)+sum(n*abs(z) for n,z in enumerate(coef))
    def increments(p, q, depth=0):
        u,v = value(*p), value(*q)
        move = dr*a(abs(p[0]-q[0]))+dt*a(abs(p[1]-q[1]))
        if abs(u) > move+eps:
            z = u.conjugate()*v
            assert z.real>0
            return [z.arg()]
        assert depth<16,(p, q, u)
        m = tuple((x+y)/2 for x,y in zip(p,q))
        return increments(p,m,depth+1)+increments(m,q,depth+1)

    points = [(lo,left),(hi,left),(hi,right),(lo,right),(lo,left)]
    args = [v for p,q in zip(points,points[1:]) for v in increments(p,q)]
    winding = sum(args)/(2*arb.pi())
    assert winding > a('-1.01') and winding < a('-.99'),winding
    print('Endpoint angular node residual',worst.str(8),'outgoing pressure error',eps.str(8))
    print('Radial and angular derivative bounds',dr.str(8),dt.str(8))
    print('Accepted contour segments',len(args),'winding',winding.str(10))


if __name__=='__main__':
    verify()
