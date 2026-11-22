"""Verified failure of the two-Born-mode quotient after changing the outer
coating to 1+eps*cos(theta) on an exactly resonant physical spherical shell.
All computations are by a finite Legendre product and Arb interval arithmetic.
"""
import importlib.util
from pathlib import Path

path=Path(__file__).with_name("tapered-born-spherical-check.py")
spec=importlib.util.spec_from_file_location("spherical",path)
model=importlib.util.module_from_spec(spec)
spec.loader.exec_module(model)
arb,acb,ctx=model.arb,model.acb,model.ctx


def coat(values,eps):
    # Coefficients in the unnormalized Legendre basis after multiplication.
    out=[]
    for l in range(len(values)-1):
        value=values[l]+eps*(l+1)*values[l+1]/(2*l+3)
        if l:
            value+=eps*l*values[l-1]/(2*l-1)
        out.append(value)
    return out


def main():
    ctx.prec=256
    b=arb(1)
    a=b+arb.pi()
    A=[]
    g=[]
    for l in range(5):
        hb,jb=model.outgoing_and_regular(b,l)
        ha,ja=model.outgoing_and_regular(a,l)
        free=ja-jb*ha/hb
        A.append(acb(0,1)*a*a*ha*free)
        g.append((2*l+1)*acb(0,1)**l*free)
    for eps in map(arb,("0",".1",".35",".70")):
        first=coat(g,eps)
        second=coat([am*f for am,f in zip(A,first)],eps)
        for l in (1,2):
            prediction=A[l]*first[l]**2/(g[l]*second[l])
            error=abs(1-prediction)
            print("eps",float(eps),"mode",l,"relative error",float(error))
            assert error.rad()<arb("1e-48")
            if eps==0:
                assert error<arb("1e-48")
            else:
                assert error > eps/50


if __name__=="__main__":
    main()
