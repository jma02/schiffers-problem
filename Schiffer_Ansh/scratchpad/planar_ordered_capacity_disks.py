"""Compare exact circular partial waves with the uniform ordered-capacity term."""
import os
from pathlib import Path
import sys
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'.publication').is_dir())
sys.path.insert(0,str(ROOT/'.publication'/'beam-validation-deps'))
from flint import acb,arb,ctx

ctx.prec=480
i=acb(0,1); pi=arb.pi(); gamma=arb.const_euler()

def circle(a,k,cosines):
    x=a*k
    value=acb(0)
    for n,weight in enumerate(cosines):
        J=x.bessel_j(n)
        H=acb(J,x.bessel_y(n))
        value+=weight*J/H
    return -4*i*value

def run():
    # d=(1,0), receiver=(-1,0), so every paired nonzero mode has weight 2(-1)^n.
    nonzero=[arb(1)]+[arb(2*(-1)**n) for n in range(1,24)]
    for b in [arb(1)/2,1-arb('1e-20'),arb('1e-25')]:
        print('interior radius',b.str(35),flush=True)
        for k in [arb('1e-2'),arb('1e-4'),arb('1e-8'),arb('1e-14')]:
            C=(2/k).log()-gamma+i*pi/2;D=C-b.log()
            ref=2*pi*(-b.log())/(C*D)
            big,small=circle(arb(1),k,nonzero),circle(b,k,nonzero)
            cen=(big-small)/ref-1
            ecc=(big-(2*i*k*(1-b)).exp()*small)/ref-1
            scale=k*(1/k).log()
            predicted=2*(1-b)/(-b.log())
            print('k',float(k),'center error',float(abs(cen)),'eccentric error',float(abs(ecc)),
                  'scaled eccentric',float(abs(ecc)/scale),'limit',float(predicted),flush=True)
            assert abs(cen)<5*k*k*(1/k).log()**2
            assert abs(ecc)<5*scale

if __name__=='__main__':run()
