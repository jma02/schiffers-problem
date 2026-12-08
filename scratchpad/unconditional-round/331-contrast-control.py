"""Certify the full traveling-plane contrast reversal for two concentric balls."""

from fractions import Fraction as F
from functools import cache
from math import prod
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from soft_disk_cert_ia import Cx, Iv, const, sincos


K, X = F(1,10), F(1,5)
STEP, ORDER = F(1,16), 32


def around(value, error):
    return Iv(const(value-error).lo, const(value+error).hi)


def transfer_column(l, shift, center, a, b):
    """Taylor transfer of v''=(l(l+1)/r²+shift)v from radius center."""
    c=[F(a), F(b)]
    for n in range(ORDER):
        rhs=(l*(l+1)+shift*center**2-n*(n-1))*c[n]
        rhs-=2*center*n*(n+1)*c[n+1]
        if n>=1: rhs+=2*shift*center*c[n-1]
        if n>=2: rhs+=shift*c[n-2]
        c.append(rhs/(center**2*(n+2)*(n+1)))
    # On |r-center|<=1/4 the coefficient magnitude is at most 256.
    # The initial infinity norm of (v,v'/16) is <=1 for either column.
    # The first-order system has norm <=16, giving sup <= exp(4)<64.
    assert l*(l+1)/F(3,4)**2+abs(shift)<=256
    tail=F(1,4)**(ORDER+1)/(1-F(1,4))
    value=sum(c[n]*STEP**n for n in range(ORDER+1))
    slope=sum((n+1)*c[n+1]*STEP**n for n in range(ORDER+1))
    return around(value,64*tail),around(slope,1024*tail)


def shell(l, z, wavenumber=K):
    v, d=Iv(0),Iv(1)
    for j in range(16):
        r=1+j*STEP
        shift=z-wavenumber*wavenumber
        a,b=transfer_column(l,shift,r,1,0)
        c,e=transfer_column(l,shift,r,0,1)
        v,d=a*v+c*d,b*v+e*d
    return v,d


@cache
def regular(l):
    # Alternating spherical Bessel series for x*j_l(x).
    term=X**(l+1)/prod(range(1,2*l+2,2))
    value=term
    for n in range(1,15):
        term=-term*X**2/(2*n*(2*l+2*n+1))
        value+=term
    error=abs(term*X**2/(2*15*(2*l+31)))
    return around(value,error)


@cache
def irregular(l):
    # x*y_l(x); upward recurrence is stable at x=1/5.
    s,c=sincos(const(X))
    if l==0:return -c
    if l==1:return -c/const(X)-s
    return irregular(l-1)*const(F(2*l-1)/X)-irregular(l-2)


def row(l,z):
    v,d=shell(l,F(z))
    a,b=regular(l),irregular(l)
    ap=a*const(F(l+1)/X)-regular(l+1)
    bp=b*const(F(l+1)/X)-irregular(l+1)
    return const(K)*v*ap-d*a,const(K)*v*bp-d*b


def hard_ball_channels(radius, count):
    """Unitary partial waves via exact rational reduced Hankel recurrences."""
    sine, cosine = sincos(const(2 * radius))
    phase = Cx(cosine, -sine)
    previous = (F(0), F(-1))
    current = (F(-1), F(-1, radius))
    for degree in range(count):
        real, imag = previous
        norm = real**2 + imag**2
        quotient = Cx(const((imag**2 - real**2) / norm), const(2 * real * imag / norm))
        yield phase * quotient
        scale = F(2 * degree + 3, radius)
        previous, current = current, (scale * current[0] - real, scale * current[1] - imag)


def check_resolvent_index_control():
    """Two negative directions occur for distinguishable radii 17 and 20."""
    count = 60
    diagonal, cross = Iv(0), Cx(Iv(0))
    for degree, (inner, outer) in enumerate(zip(hard_ball_channels(17, count),
                                                hard_ball_channels(20, count))):
        reflected = Cx(inner.re, -inner.im)
        weight = -(2 * degree + 1) * (reflected * outer).im
        diagonal += weight
        cross += reflected * weight * (-1)**degree

    # For l>=count, (2l+1)|Im(conj(Sa)*Sb)| <= 4*b^(l+1)/(2l-1)!!.
    # Consecutive majorants have ratio b/(2l+1).
    first = F(4 * 20**(count + 1), prod(range(1, 2 * count, 2)))
    tail = const(first / (1 - F(20, 2 * count + 1)))
    upper = diagonal + Iv(cross.absup()) + 2 * tail
    assert upper.hi < -13
    sine, _ = sincos(const(3))
    assert sine.lo > 0  # Their hard monopoles differ by 2|sin(20-17)|.
    print(f"Radii 17 and 20: largest eigenvalue of the scaled overlap < {upper.hi:.8f}.")


if __name__=="__main__":
    check_resolvent_index_control()
    # At l>=9, the shell fundamental solution and its derivative stay
    # positive since l(l+1)/r²+z-k²>0. The note proves |s_l-1|<=4x^(l+1).
    assert 9*10/F(4)-20-K*K>0
    t=X**2
    tail=64*t**10*(F(19)/(1-t)+2*t/(1-t)**2)
    assert tail<F(1,10**10)
    base=[row(l,0) for l in range(9)]
    targets={-10:(F(39380,10**6),F(39381,10**6)),
              10:(F(18750,10**6),F(18751,10**6)),
              -20:(F(295,10**6),F(296,10**6)),
              20:(F(24092,10**6),F(24093,10**6))}
    static={}
    for z in targets:
        for l in range(9):
            v,d=shell(l,F(z),F(0))
            # A decaying exterior static reduced field is proportional to r^-l.
            matching=d+const(F(l,2))*v
            assert matching.lo>0 or matching.hi<0
            if l==0:
                static[z]=(1-v/d).sqr()
    assert static[-10].lo>static[10].hi and static[-20].hi<static[20].lo
    print("All four static problems are nonresonant and the two inequalities are strict.")
    for z,(lo,hi) in targets.items():
        total=Iv(0)
        for l,(c,d) in enumerate(base):
            a,b=row(l,z)
            denom=(a.sqr()+b.sqr())*(c.sqr()+d.sqr())
            assert denom.lo>0
            total+=(2*l+1)*4*(a*d-b*c).sqr()/denom
        result=total+Iv(0,const(tail).hi)
        assert np.isfinite(result.lo) and np.isfinite(result.hi)
        assert const(lo).hi<result.lo and result.hi<const(hi).lo
        print(f"{z:+3}: {lo} < D < {hi}  [{result.lo:.14g}, {result.hi:.14g}]")
