"""Enclose every exterior pressure at r>=19/8 for every incident at k=6.7."""

import os
from pathlib import Path
import runpy
import numpy as np


def verify():
    os.environ['SCHIFFER_TRILOBE_K']='6.7'
    m=runpy.run_path(str(Path(__file__).with_name('trilobe-exterior-rings.py')))
    a,pi,k,probe=m['arb'],m['pi'],m['k'],m['probe'];N=m['N']
    def radial_bound(r,plane):
        h=m['hankels'](k*r)
        h.append(2*N*h[-1]/(k*r)-h[-2]);h.append(2*(N+1)*h[-1]/(k*r)-h[-2]);h=list(map(abs,h))
        return (k*k if plane else 0)+k*k/4*sum((h[abs(n-2)]+2*h[n]+h[n+2])*abs(m['den'][n])*
                sum(abs(z) for tab in m['bank'] for z in tab[n]) for n in range(N+1))
    def low(b):
        return np.minimum(np.minimum(b[:-1,:-1],b[1:,:-1]),np.minimum(b[:-1,1:],b[1:,1:]))
    for inc,lo,hi,steps,nt,nd in [(True,a(19)/8,a(7),296,896,180),(False,a(7),a(33),416,288,72)]:
        step=(hi-lo)/steps;last=None;worst=1.;rr=radial_bound(lo,inc)
        for j in range(steps+1):
            r=lo+step*j;co,err,bt,bd,unused=m['coefficients'](r,inc)
            u,v=m['grid_values'](co,nt,nd)
            # For a fixed radial slab use endpoint angular interpolation errors
            # plus the pure radial second derivative bound, so no extrapolation
            # of endpoint theta/delta estimates into the slab is required.
            if inc: info=np.stack([low(u),low(-u),low(v),low(-v)])
            else:
                assert max(abs(u).max(),abs(v).max())<50*probe
                info=a(int((u*u+v*v).max())).sqrt()/probe
            e=(err if inc else 2*err)+(bt*(2*pi/nt)**2+bd*(pi/(3*nd))**2)/8
            if last is not None:
                old,oe=last
                error=oe.max(e)+rr*step**2/8+a(2)/100000
                if inc: margin=a(int(np.minimum(old,info).max(axis=0).min()))/probe
                else: margin=1-old.max(info)
                assert margin>error,(r,margin,error,rr,nt,nd)
                worst=min(worst,float((margin-error).lower()))
            last=info,e
            if j%40==0 or j==steps: print('outer pressure radius',float(r),'current worst native margin',worst,flush=True)
    # The existing all-angle cap .833 already covers every r>=32.2.
    print('Whole outer fluid covered for every incidence, r>=19/8.')


if __name__=='__main__':verify()
