"""Genuinely prolate two-wall scalar matching at one fixed frequency.

Compare the first coating Taylor coefficient extracted from transmission solves with
the physical Dirichlet endpoint. Accuracy figures are floating-point checks.
"""
import cmath
import importlib.util
import math
from pathlib import Path
import numpy as np

path=Path(__file__).with_name("prolate-shape-born-inversion.py")
spec=importlib.util.spec_from_file_location("prolate",path)
model=importlib.util.module_from_spec(spec)
spec.loader.exec_module(model)
lam=model.angular_eigenvalue(30)


def outgoing(radius):
    u,du=model.jost(radius,lam,start=72,step=.26,degree=22)
    p=radius**2-1
    return u/math.sqrt(p),(du-radius*u/p)/math.sqrt(p)


def coefficient(inner,outer,do):
    oi,_=outgoing(inner)
    tb=oi.real/oi
    g=outer.real-tb*outer
    dg=do.real-tb*do
    # Physical matching of exterior and shell trace and derivative jump.
    samples=[]
    radius=.025
    phases=np.exp(2j*math.pi*np.arange(40)/40)
    for phase in phases:
        t=radius*phase
        matrix=np.array([[outer,-g],[do,-dg-t*g]],complex)
        samples.append(np.linalg.solve(matrix,[-g,-dg])[0])
    return np.mean(np.array(samples)/phases)/radius,tb-outer.real/outer


def rotated_interface_test(law_outer,law_inner):
    # R = c*value+s*derivative and S=-s*value+c*derivative preserve Wronskian.
    a,b=8.,3.4
    outer,do=outgoing(a)
    inner,di=outgoing(b)
    ci,si=np.cos(law_inner),np.sin(law_inner)
    native=ci*inner+si*di
    tb=native.real/native
    co,so=np.cos(law_outer),np.sin(law_outer)
    radial=co*outer+so*do
    other=-so*outer+co*do
    g=radial.real-tb*radial
    dg=other.real-tb*other
    phases=np.exp(2j*math.pi*np.arange(40)/40)
    samples=[]
    for phase in phases:
        t=.025*phase
        samples.append(np.linalg.solve([[radial,-g],[other,-dg-t*g]],[-g,-dg])[0])
    b1=np.mean(np.array(samples)/phases)/.025
    beta=1j/((a*a-1)*radial**2)
    z=cmath.sqrt(b1/beta)
    if z.imag<0:
        z=-z
    exact=tb-radial.real/radial
    err=abs(beta*z-exact)
    print("outer, inner law angles",law_outer,law_inner,"error",err)
    assert err<1e-12


def main():
    a=8
    oa,do=outgoing(a)
    p=a*a-1
    beta=1j/(p*oa**2)
    assert abs((oa.conjugate()*do).imag*p-1)<2e-13
    def resonant(r):
        o,_=outgoing(r)
        return (oa*o.conjugate()).imag
    lo,hi=4.4,5.1
    assert resonant(lo)*resonant(hi)<0
    for _ in range(47):
        mid=(lo+hi)/2
        if resonant(lo)*resonant(mid)<=0:
            hi=mid
        else:
            lo=mid
    root=(lo+hi)/2
    print("silent inner semimajor coordinate",root)
    for b in [2.8,4.2,6.75,7.99]:
        b1,endpoint=coefficient(b,oa,do)
        z=cmath.sqrt(b1/beta)
        if z.imag<0:
            z=-z
        err=abs(beta*z-endpoint)
        print("inner",b,"first size",abs(b1),"endpoint size",abs(endpoint),"error",err)
        assert err<1e-10
    for outer_law,inner_law in [(0.,math.pi/2),(math.pi/2,0.),(.32,-.51)]:
        rotated_interface_test(outer_law,inner_law)
    for h in [.04,.02,.01,.005]:
        a1,ap=coefficient(root+h,oa,do)
        b1,bp=coefficient(root-h,oa,do)
        print("half-gap",h,"endpoint / h",abs(ap-bp)/h,"first Born / h^3",abs(a1-b1)/h**3)
        assert 1<abs(ap-bp)/h<3 and .1<abs(a1-b1)/h**3<20


if __name__=="__main__":
    main()
