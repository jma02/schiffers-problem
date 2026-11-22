"""Rational interval proof of the zero-free 3D hard bound for kR <= 71/100."""

import argparse
import sys
from math import factorial
from pathlib import Path

here = Path(__file__).resolve().parent
if not (here / "small_hard_certificate.py").is_file():
    sys.path.insert(0, str(here.parent / "shell"))

from small_hard_certificate import (
    Box, MODES, ONE, ORDER, PI_LOWER, SCALE, TWO, ZERO, polynomial, rational,
    rotated, trig_small,
)

L = rational(7, 5)
TINY = Box(0, rational(1, 10**12).high)


def absolute(z):
    return Box(0 if z.low <= 0 <= z.high else min(abs(z.low), abs(z.high)),
               max(abs(z.low), abs(z.high)))


def product(x, y):
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c


def modulus(z):
    return (z[0].square() + z[1].square()).sqrt()


def bound(q):
    q2 = q.square()
    beta = ONE - rational(4)*q2/PI_LOWER.square()
    bh = ONE - q2/rational(37,20).square()
    cosine, sine = trig_small(q,False), trig_small(q,True)
    angle = (L-ONE)*q
    rot = trig_small(angle,False), trig_small(angle,True)
    nsum, nreal = ZERO, ZERO
    modes = []
    lead, radial = ONE, ONE/L
    for ell, (cp, sp, sqpoly, loss) in enumerate(MODES):
        cnt = rational(2*ell+1)
        a, b = polynomial(cp,q), polynomial(sp,q)
        aq, bq = polynomial(cp,L*q), polynomial(sp,L*q)
        sq = polynomial(sqpoly,q2)
        gamma = rational(ell+1)-polynomial(loss,q2)/sq
        sigma = q*lead.square()/sq
        gr, gi = rotated(lead*(cosine*a-sine*b)/sq,
                         -lead*(sine*a+cosine*b)/sq,ell)
        if ell==0:
            gr=gr-ONE+q2/rational(6)
            gi=gi+q
        weight=cnt/gamma
        nsum+=weight*(gr.square()+gi.square())
        nreal+=weight*gr.square()
        tr=product(rot,(radial*(aq*a+bq*b)/sq,
                        radial*(bq*a-aq*b)/sq))
        size=radial*(polynomial(sqpoly,(L*q).square())/sq).sqrt()
        term, jj=ONE,ONE
        for j in range(1,9):
            term=-term*q2/rational(2*j*(2*ell+2*j+1))
            jj+=term
        rem=rational(1,factorial(18)).high
        inc=rotated((jj+Box(-rem,rem))*lead/cnt,ZERO,ell)
        if ell==0:
            inc=(inc[0]-ONE,inc[1])
        modes.append((cnt,weight,gamma,sigma,gr,gi,tr,size,inc))
        lead=lead*q/cnt
        radial=radial/L

    nsum+=TINY
    nreal+=TINY
    h=(nsum+q2.square()/rational(20)+q2*nreal.sqrt()/rational(3)).sqrt()
    b0=h/(TWO*beta)
    ball=b0+q2/(rational(12)*beta)
    den_real=ONE-q2/rational(6)
    den2=den_real.square()+q2
    gr0,gi0=modes[0][4:6]
    v0r=(gr0*den_real-gi0*q)/den2
    v0i=(gr0*q+gi0*den_real)/den2
    dm=q2*(rational(1,6)+h/(beta*rational(20).sqrt()))/den2.sqrt()
    bx=q2*(absolute(ONE+v0r)+dm)
    gamma1,sigma1=modes[1][2:4]
    eb=bx/(rational(6)*gamma1.sqrt())
    ds=sigma1*b0/gamma1
    rc2,kr,ki,kfull=ZERO,ZERO,ZERO,ZERO
    center_real,center_full=ZERO,ZERO
    for ell,(cnt,weight,gamma,sigma,gr,gi,tr,size,inc) in enumerate(modes):
        if ell==0:
            center=(v0r-inc[0],v0i-inc[1])
            center_real=product(center,tr)[0]
            center_full=size*modulus(center)
            continue
        zi=gi/(TWO*beta*gamma)
        rr=gr-sigma*zi
        rc2+=weight*rr.square()
        kr+=weight*tr[0].square()
        ki+=weight*tr[1].square()
        kfull+=weight*size.square()
        center=(rr/(TWO*bh*gamma)-inc[0],zi-inc[1])
        center_real-=cnt*absolute(product(center,tr)[0])
        center=(gr/(TWO*beta*gamma)-inc[0],zi-inc[1])
        center_full+=cnt*size*modulus(center)
    geom=ONE/L.square()
    tail=rational(3)*radial.square()*(rational(2*ORDER+3)/(ONE-geom)
                                     +TWO*geom/(ONE-geom).square())
    rc2+=TINY
    rcball=((rc2+bx.square()/rational(45)+eb.square()+TWO*eb*rc2.sqrt()).sqrt()
            +eb+TWO*ds)/(TWO*bh)
    monopole=dm/L
    real=trig_small(L*q,False)+center_real-TINY-monopole
    real-=rcball*(kr+tail).sqrt()+b0*(ki+tail).sqrt()
    outer=monopole+center_full+TINY+ball*(kfull+tail).sqrt()
    return real,outer


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--subdivisions",type=int,default=1024)
    args=parser.parse_args()
    lowest=SCALE
    biggest=0
    for step in range(args.subdivisions):
        den=100*args.subdivisions
        left,right=rational(71*step,den),rational(71*(step+1),den)
        m,w=bound(Box(left.low,right.high))
        lowest=min(lowest,m.low)
        biggest=max(biggest,w.high)
    print("intervals",args.subdivisions,"outgoing upper numerator",biggest,
          "positive real lower numerator",lowest,"denominator",SCALE)
    assert lowest>0 and biggest<SCALE
