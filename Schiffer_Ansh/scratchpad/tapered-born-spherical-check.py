"""Interval test of finite Born-coefficient endpoint summation on a resonant shell.
Uses python-flint. The calibrated channel has scalar Dirichlet endpoint one.
"""
from pathlib import Path
import os
import sys
local=Path(__file__).resolve().parent.parent/".publication"/"beam-validation-deps"
if local.is_dir():
    sys.path.insert(0,str(local))
from flint import arb, acb, ctx


def outgoing_and_regular(x, n):
    j0=x.sin()/x
    y0=-x.cos()/x
    j1=(j0-x.cos())/x
    y1=(y0-x.sin())/x
    for ell in range(1,n):
        j0,j1=j1,(2*ell+1)*j1/x-j0
        y0,y1=y1,(2*ell+1)*y1/x-y0
    j,y=(j0,y0) if n==0 else (j1,y1)
    return acb(j,y),j


def shell_mode(n):
    b=arb(1)
    a=b+arb.pi()
    hb,jb=outgoing_and_regular(b,n)
    ha,ja=outgoing_and_regular(a,n)
    return acb(0,1)*a*a*ha*(ja-jb*ha/hb)


def estimate(A,T,N,m):
    # int_0^1 u^j w_m(u) du = (m+1)_(j+1) / [(j+1) (2m+2)_(j+1)].
    z=acb(0,1)*A*T
    term=acb(1)
    beta=arb(1)/2
    value=acb(0)
    for j in range(N):
        value+=term*beta/(j+1)
        term*=z/(j+1)
        beta*=arb(m+2+j)/(2*m+3+j)
    return -z*value


def main():
    for n in (1,2):
        for N in (32,64,128,256,512):
            ctx.prec=max(160,2*N)
            assert abs(shell_mode(0)) < arb("1e-38")
            A=shell_mode(n)
            assert A.imag>0
            T=arb(N)/(4*abs(A))
            errors=[abs(estimate(A,T,N,m)-1) for m in (0,3,7)]
            assert max(float(e.rad()) for e in errors)<1e-23
            print(n,N," ".join("%.10g"%float(e) for e in errors))
            if N==512:
                assert errors[2]<arb("1e-5")


if __name__=="__main__":
    main()
