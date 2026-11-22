"""Rigorous tensor trigonometric sampling bounds for a verified wall spectrum."""

from pathlib import Path
import importlib.util
import math
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("verified_modal",HERE/"cubic-incidence-modal-residual.py")
verified=importlib.util.module_from_spec(spec)
spec.loader.exec_module(verified)
from flint import acb,arb


def gradient(filename, angular=512, spatial=4096, wall_order=512):
    data=np.load(filename)
    centers=data["center"]
    radii=data["uncertainty"]
    nmode,count=centers.shape
    limit=(nmode-1)//2
    modes=list(range(-limit,limit+1))
    orders=list(range(-wall_order,wall_order+1))
    assert 2*wall_order<min(count,spatial) and 2*limit<angular
    # The cache stores rounded midpoints and the radius sum. Converting each
    # double adds twice the usual relative rounding unit and underflow unit.
    def ball(l,n):
        c=centers[l+limit,n%count]
        r=radii[l+limit,n%count]
        extra=2**-49*(abs(c.real)+abs(c.imag)+r)+1e-300
        u=arb(0,(arb(float(r))+arb(extra)).upper())
        return acb(arb(float(c.real))+u,arb(float(c.imag))+u)
    unresolved=[arb(0),arb(0),arb(0)]
    norms=[arb(0),arb(0),arb(0)]
    optical={}
    for index in range(count):
        n=index if index<count//2 else index-count
        if abs(n)>wall_order:
            total=sum(abs(ball(l,n)) for l in modes)
            for j in range(3):
                unresolved[j]+=abs(n)**j*total
            continue
        row=[acb(0)]*angular
        for l in modes:
            row[l%angular]=ball(l,n)
        optical[n]=acb.dft(row)
    for a in range(angular):
        for j in range(3):
            row=[acb(0)]*spatial
            for n in orders:
                row[-n%spatial]=(acb(0,n)**j)*optical[n][a]
            bound=max(abs(x).upper() for x in acb.dft(row))
            norms[j]=norms[j].max(bound)
    packet=(1-(arb.pi()*limit/angular)**2/2)*(1-(arb.pi()*wall_order/spatial)**2/2)
    assert packet>0
    totals=[norms[j]/packet+unresolved[j]+arb(float(data["tail"][j]))*(1+arb(2)**-50)
                          +arb(float(data["extra"][j]))*(1+arb(2)**-50)
            for j in range(3)]
    print("raw node norms, tail above spatial order",*[float(z.upper()) for z in norms],
          *[float(z.upper()) for z in unresolved],flush=True)
    print("verified tensor wall F0,F1,F2",*[float(z.upper()) for z in totals],flush=True)
    result=verified.physical_bound(*totals)
    print("uniform physical real exterior gradient on B4",result.upper(),flush=True)
    return totals,result


if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"cubic-incidence-mfs448-wall-spectrum.npz"
    gradient(path)
