"""Count all native vortices above r=6.5 for one certified incidence by circle degree."""

from fractions import Fraction
import math
import os
from pathlib import Path
import runpy

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

previous=runpy.run_path(str(Path(__file__).with_name("cubic_shadow_bernstein.py")))
shadow=previous["shadow"]
v=shadow.v


def polygon_winding(poly):
    following=np.roll(poly,-1)
    total=0
    for i in np.flatnonzero((poly.imag>0)!=(following.imag>0)):
        a,b=poly[i],following[i]
        det=Fraction(float(a.real))*Fraction(float(b.imag))-Fraction(float(a.imag))*Fraction(float(b.real))
        if a.imag<=0<b.imag and det>0: total+=1
        if b.imag<=0<a.imag and det<0: total-=1
    return total


def count(coeff,R,alpha,nodes=65536):
    r=v.arb(str(R)); angle=v.arb(str(alpha))
    frame=(v.ii*angle).exp()
    cphi=[(-v.ii*int(l)*angle).exp() for l in shadow.co.INC]
    anchor=v.hankel_sequence(16*v.arb("2.7"),100)
    numerator=v.hankel_sequence(16*r,100)
    wave=np.zeros(nodes,complex)
    kernel=16*r+(16*r)**2
    for m,row in zip(shadow.co.SPATIAL,coeff):
        m=int(m)
        val=sum(v.from_dyadic(z)*phase for z,phase in zip(row,cphi))*numerator[abs(m)]/anchor[abs(m)]
        wave[m%nodes]=v.midpoint(val,v.arb("2e-15"))
        kernel+=abs(val)*m*m
    tw=np.array([v.midpoint(x,v.arb("1.3e-16")) for x in v.angular_nodes(nodes)])
    trial=v.unit_exp(float(16*r)*np.real(tw*np.conj(v.midpoint(frame,v.arb("1.3e-16")))))-v.radix_transform(wave,tw,1)
    nxt=np.roll(trial,-1)
    delta=nxt-trial
    projection=np.clip(-np.real(trial*np.conj(delta))/np.maximum(abs(delta)**2,1e-100),0,1)
    close=trial+projection*delta
    unit=np.conj(close)/np.maximum(abs(close),1e-100)
    minimum=np.minimum(np.real(trial*unit),np.real(nxt*unit)).min()-1e-12
    error=float(kernel*(2*v.pi/nodes)**2/8)+.89e-6+1e-9
    assert minimum>error
    winding=polygon_winding(trial)
    print("radius",r,"angle",angle,"chord clearance",minimum,"error",error,"winding",winding)
    return winding


if __name__=="__main__":
    coeff=previous["coefficient_bank"]()
    v.ctx.prec=448
    assert count(coeff,6.5,"5.051316912178888")==-1
