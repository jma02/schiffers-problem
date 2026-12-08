"""Check the two obstructed Taylor traces and the circular-segment area bound."""

import sys
from functools import lru_cache
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from soft_disk_cert_ia import Cx, Iv, PI, jseries, sincos

def unit(t):
    """Outward-rounded enclosure of exp(it)."""
    s, c = sincos(t)
    return Cx(c, s)

def defects(order, gamma, pole):
    """Coefficients of powers of t in the first obstructed trace."""
    zero = Cx(Iv(0))
    coeff = {(order, 0): {0: Cx(Iv(0), Iv(0.5)),
                           order: Cx(Iv(0), Iv(-0.5))}}
    @lru_cache(None)
    def polar(n):
        return unit(gamma*n)
    @lru_cache(None)
    def angular(n):
        return unit(-pole*n)

    defects = []
    for N in range(order+2, 3*order+1, 2):
        for v in range(1, (N-order)//4+1):
            row = [zero]*(N+1)
            for j in range((N-order-4)//2+1):
                prev = coeff.get((N-4-2*j, v-1), {})
                for b in range(j+1):
                    c = j-b
                    weight = angular(b-c)*((b+1)*(c+1))
                    for q, old in prev.items():
                        p = q+2*b+2
                        row[p] = row[p]-weight*old/(p*(N-p))
            row[0] = row[N] = Cx(-sum(z.re for z in row)/2)
            rem = sum((z*polar(2*p-N)).re for p,z in enumerate(row))
            if N == 3*order:
                defects.append(rem)
            else:
                im = rem/(2*polar(N).im)
                row[N] = row[N]+Cx(Iv(0), im)
                row[0] = row[0]-Cx(Iv(0), im)
                coeff[N,v] = dict(enumerate(row))
    return defects


def main():
    bins = np.arange(4096)
    q = Iv(bins, bins+1)/4096
    g = PI/3
    d3, = defects(3, g, 2*g*q)
    assert np.min(d3.lo) > 0.036

    g = 2*PI/5
    beta = 2*g
    d0 = beta*37/100
    d1 = beta-d0
    def area_factor(d):
        return PI-d+sincos(2*d)[0]/2
    ratio = sincos(d0)[0]/sincos(d1)[0]
    area = area_factor(d0)+ratio.sqr()*area_factor(d1)
    assert jseries(Iv([3833])/1000, 1)[1,0].hi < 0
    assert (area*(Iv(3833)/1000).sqr()).hi < 54.14
    assert (3*PI*(Iv(12)/5).sqr()).lo > 54.28

    a5, b5 = defects(5, g, beta*(37+26*q)/100)
    assert np.min(a5.lo) > 0.007
    assert np.min(b5.lo) > 0.00048
    print(float(np.min(d3.lo)), float(area.hi), float(np.min(a5.lo)), float(np.min(b5.lo)))


if __name__ == "__main__":
    main()
