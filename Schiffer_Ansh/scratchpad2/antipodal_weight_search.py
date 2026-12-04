"""Numerical screen for the even antipodal Fourier constraint, not a proof."""

import argparse
from functools import lru_cache

import numpy as np
from flint import arb, ctx


def search(frequency, maximum):
    a = np.arange(.005,.246,.01)
    b = np.arange(.245,maximum+.001,.005)
    radial = np.r_[a,b,1.]
    k = arb(str(frequency))

    @lru_cache(maxsize=None)
    def basis(p):
        order = arb(str(p)).sqrt()
        output = []
        for r in radial:
            x = k*arb(str(r))
            j, y = x.bessel_j(order), x.bessel_y(order)
            output.append([float(j),float(y),float(order*j/x-x.bessel_j(order+1)),
                           float(order*y/x-x.bessel_y(order+1))])
        return np.array(output).T

    def rim(n,p):
        j,y,jp,yp = basis(n*n)
        x,z,xp,zp = basis(p)
        i, o = slice(len(a)),slice(len(a),-1)
        # Positive Wronskian factors at both interfaces can be omitted.
        c1, c2 = j[i]*zp[i]-jp[i]*z[i], jp[i]*x[i]-j[i]*xp[i]
        value = c1[:,None]*x[o]+c2[:,None]*z[o]
        slope = c1[:,None]*xp[o]+c2[:,None]*zp[o]
        at_end_value = j[-1]*yp[o]-y[-1]*jp[o]
        at_end_slope = y[-1]*j[o]-j[-1]*y[o]
        return value*at_end_value+slope*at_end_slope

    best = []
    for n,stop,cutoff in [(0,3,0),(2,4,0),(4,13,1.1),(6,14,1.1),(8,15,1.1)]:
        choices = np.arange(cutoff,stop+.001,.05)
        required = np.full((len(a),len(b)),np.inf)
        for raw_p in choices:
            p = round(raw_p,5)
            good = rim(n,p) < 0 if n in (0,2) else rim(n,p) > 0
            required[good] = np.minimum(p,required[good])
        best.append(required)
    goal,p2,p4,p6,tail = best
    with np.errstate(divide='ignore',invalid='ignore'):
        cost = 2/(4-p2)+2/(16-p4)+2/(36-p6)
        for n in range(8,1001,2):
            cost += 2/(n*n-tail)
        cost += .0011
        metric = goal*cost
    metric[(~np.isfinite(metric))|(p2>=4)|(a[:,None]>=b[None,:])] = np.inf
    for index in np.argsort(metric.ravel())[:5]:
        i,j = np.unravel_index(index,metric.shape)
        print("inner,outer, product, p0,p2,p4,p6,tail:",
              tuple(round(float(z),5) for z in [a[i],b[j],metric[i,j]]+
                    [m[i,j] for m in best]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--k",type=float,default=7.016)
    parser.add_argument("--outer",type=float,default=.50)
    args = parser.parse_args()
    ctx.prec = 80
    search(args.k,args.outer)
