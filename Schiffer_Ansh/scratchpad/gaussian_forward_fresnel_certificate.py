"""Certify a forward-receiver scalar coincidence for two eccentric sound-soft disks."""

from fractions import Fraction as Q
from math import factorial

import numpy as np

from gaussian_scan_zero_certificate import (Box, ORDER, SERIES_ERROR, add, complex_modes,
                                           constants, mul, rational_box, scale)


def trig_small(x):
    assert np.max(np.maximum(abs(x.lo),abs(x.hi)))<1
    sq=-x.square()
    s,st=x,x
    c,ct=Box(1),Box(1)
    for j in range(1,14):
        st=st*sq/((2*j)*(2*j+1))
        ct=ct*sq/((2*j-1)*(2*j))
        s,c=s+st,c+ct
    assert Q(1,factorial(28))<Q(1,10**29)
    return c.widen(1e-29),s.widen(1e-29)


def trig_quadrant(reduced,quadrant):
    c,s=trig_small(reduced)
    def pick(choices):
        return Box(np.choose(quadrant%4,[z.lo for z in choices]),
                   np.choose(quadrant%4,[z.hi for z in choices]))
    return pick((c,-s,-c,s)),pick((s,c,-s,-c))


def exp_negative(x):
    x=x/32
    assert np.max(np.maximum(abs(x.lo),abs(x.hi)))<1
    p,t=Box(1),Box(1)
    for j in range(1,27):
        t=t*x/j
        p=p+t
    assert 3*Q(1,factorial(27))<Q(1,10**26)
    p=p.widen(1e-26)
    for _ in range(5):
        p=p.square()
    return p


def average(values):
    while len(values.lo)>1:
        values=values[::2]+values[1::2]
    return values[0]/1024


def magnitude(value):
    return float(max(abs(value.lo),abs(value.hi)))


def main():
    n=1024
    pi_center=constants()[0]
    pi=rational_box(pi_center-SERIES_ERROR,pi_center+SERIES_ERROR)
    nodes=np.arange(n)
    quadrants=(nodes+n//8)//(n//4)
    co,si=trig_quadrant((2*pi/n)*(nodes-quadrants*(n//4)),quadrants)
    dc=co-1
    weight=exp_negative(13*dc)
    outer,inner=complex_modes(32),complex_modes(8)
    X=rational_box(Q(-39891957915,10**8))
    Y=rational_box(Q(-3135100014,10**8))
    def disk(modes,x,y):
        p=(Box(0),Box(0))
        for m,mode in enumerate(modes):
            p=add(p,scale(mode,(2 if m else 1)*co[(m*nodes)%n]))
        Phase=x*dc+y*si
        q=np.rint((Phase.lo+Phase.hi)/(pi.lo)).astype(int)
        v=scale(mul(p,trig_quadrant(Phase-(pi/2)*q,q)),weight)
        phase_derivative=(-v[1],v[0])
        # Trapezoid alias error <10^-70 for value and gradient (see write-up).
        # The pointwise partial-wave truncation is <10^-22 on the real circle.
        return [[average(z).widen(3e-22) for z in term]
                for term in (v,scale(phase_derivative,dc),scale(phase_derivative,si))]
    f,dx,dy=[[a-b for a,b in zip(v,w)] for v,w in zip(disk(outer,X,Y),disk(inner,X+22,Y+6))]
    jac=[(dx[0],dy[0]),(dx[1],dy[1])]
    inverse=np.linalg.inv(np.array([[(a.lo+a.hi)/2 for a in row] for row in jac]))
    norm=max(sum((Box(abs(a)) for a in row),Box(0)).hi for row in inverse)
    step=max(magnitude(sum((a*b for a,b in zip(row,f)),Box(0))) for row in inverse)
    defect=0.
    for i,row in enumerate(inverse):
        errors=Box(0)
        for j in range(2):
            e=sum((row[m]*jac[m][j] for m in range(2)),Box(0))-(i==j)
            errors+=magnitude(e)
        defect=max(defect,float(errors.hi))
    # Use the Gaussian weight in the Hessian estimate via |dc|² <= 4,
    # |si|² <= 1 and the exact integrated unnormalized beam mass < 0.12.
    assert average(weight).hi+1e-22 < .12
    total=Box(2e-22)
    for modes in (outer,inner):
        for m,(a,b) in enumerate(modes):
            total+=(2 if m else 1)*(Box(magnitude(a))+magnitude(b))
    hessian=4*total*.12
    r=1e-7
    contraction=Box(defect)+4*Box(r)*hessian*norm
    assert contraction.hi < .2 and step < .7*r
    forward=[sum(((2 if m else 1)*w[0] for m,w in enumerate(modes)),
                 Box(0)).widen(1e-22) for modes in (outer,inner)]
    assert forward[0].lo > forward[1].hi+20
    print("forward real parts",[(float(x.lo),float(x.hi)) for x in forward])
    print("norm inverse, Newton step, Jacobian defect, Hessian bound, contraction",
          norm,step,defect,hessian.hi,contraction.hi)
    print("unique simple root within 1e-7 of (-398.91957915,-31.35100014)")


if __name__=='__main__':
    main()
