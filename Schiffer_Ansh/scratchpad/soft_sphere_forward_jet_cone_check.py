"""Prove positive spanning of axisymmetric forward-jet shape derivatives at a 3D ball."""

import math
import sys
from fractions import Fraction as Q

import numpy as np

from hard_shell_annulus_certificate import Box, lower, upper


def rigorous_array(values):
    approximation = np.array([float(value) for value in values])
    return Box(lower(approximation), upper(approximation))


def sphere_coefficients(radius, cutoff):
    """Drop the common nonzero exp(-i radius)/radius conormal factor."""
    real, imag = [], []
    for l in range(cutoff+1):
        term = Q(1)
        re, im = Q(0), Q(0)
        for j in range(l+1):
            if j % 2 == 0:
                re += (-1)**(j//2)*term
            else:
                im += (-1)**(j//2)*term
            term *= Q((l+j+1)*(l-j), 2*radius*(j+1))
        norm = re*re+im*im
        scale = (2*l+1)*(-1)**l
        real.append(scale*re/norm)
        imag.append(-scale*im/norm)
    return real, imag


def legendre_table(nodes, cutoff):
    p = [Q(1)]*len(nodes)
    table = [rigorous_array(p), rigorous_array(nodes)]
    current = nodes
    for l in range(1, cutoff):
        nxt = [((2*l+1)*z*c-l*b)/(l+1) for z,c,b in zip(nodes,current,p)]
        table.append(rigorous_array(nxt))
        p,current=current,nxt
    return table


def response_rows(radius, highest, count):
    cutoff=max(82, 3*radius+32)
    nodes = [Q(2*i,count-1)-1 for i in range(count)]
    table=legendre_table(nodes,cutoff)
    re,im=sphere_coefficients(radius,cutoff)
    first=cutoff+1
    first_bound=Q((2*first+1)*radius**first, math.prod(range(1,2*first,2)))
    # All Legendre derivatives at 1 divided by radius^(2j) are <=(l+j)^(2j).
    lead=first_bound*(first+highest)**(2*highest)
    ratio=Q(radius*(2*first+3),(2*first+1)**2)*Q(first+1+highest,first+highest)**(2*highest)
    assert ratio < Q(1,2) and lead/(1-ratio)<Q(1,10**20)
    def sums(weights):
        ca=rigorous_array([r*w for r,w in zip(re,weights)])
        cb=rigorous_array([r*w for r,w in zip(im,weights)])
        return tuple(sum((coef[l]*polynomial for l,polynomial in enumerate(table)),
                         Box(np.zeros(count))).widen(1e-20) for coef in (ca,cb))
    qa,qb=sums([Q(1)]*(cutoff+1))
    rows=[]
    weights=[Q((-1)**l) for l in range(cutoff+1)]
    for j in range(highest+1):
        va,vb=sums(weights)
        rows.extend((qa*va-qb*vb,qa*vb+qb*va))
        weights=[w*Q((l-j)*(l+j+1),2*(j+1)*radius**2) for l,w in enumerate(weights)]
    return rows


def positive_proposal(mid):
    _,_,basis=np.linalg.svd(mid,full_matrices=False)
    basis /= np.sqrt(np.mean(basis**2,axis=1))[:,None]
    point=np.zeros(len(basis))
    for _ in range(120):
        exponents=point@basis
        weights=np.exp(exponents-exponents.max())
        weights/=weights.sum()
        grad=basis@weights
        if max(abs(grad))<1e-12:
            break
        hessian=(basis*weights)@basis.T-np.outer(grad,grad)
        step=-np.linalg.pinv(hessian,rcond=1e-12)@grad
        changes=step@basis
        for backtrack in range(45):
            scale=2**(-backtrack)
            if max(scale*changes)<700 and weights@np.exp(scale*changes)<=1+scale*(grad@step)/4:
                break
        else:
            break
        point+=scale*step
    return weights*len(weights)


def certify(radius=12,highest=3,count=101):
    rows=response_rows(radius,highest,count)
    mid=np.array([(row.lo+row.hi)/2 for row in rows])
    weights=positive_proposal(mid)
    # Rescaling a column by any positive number preserves its positive cone.
    # A relative correction avoids treating tiny entropy weights as a geometric margin.
    keep=weights>1e-12
    rows=[row[keep]*Box(weights[keep]) for row in rows]
    count=int(np.sum(keep))
    weighted_mid=np.array([(row.lo+row.hi)/2 for row in rows])
    inverse=np.linalg.pinv(weighted_mid)
    weights=np.ones(count)
    def maxabs(x):
        return np.maximum(abs(x.lo),abs(x.hi))
    errors=[]
    residual=0.
    for i,row in enumerate(rows):
        defect=sum((row[j]*Box(inverse[j]) for j in range(count)),Box(np.zeros(len(rows))))
        defect=defect-Box(np.eye(len(rows))[i])
        errors.append(sum((Box(value) for value in maxabs(defect)),Box(0)).hi)
        remainder=sum((row[j]*weights[j] for j in range(count)),Box(0))
        residual=max(residual,float(maxabs(remainder)))
    error=max(errors)
    norm=max(sum((Box(abs(item)) for item in line),Box(0)).hi for line in inverse)
    assert error < 1
    margin=(Box(weights.min())-Box(norm)*residual/(1-Box(error))).lo
    print(f"ka={radius} maximum zonal order={highest}, {count} tested latitudes, "
          f"inverse defect < {error:.5g}, rescaled null minimum > {margin:.9g}")
    assert margin>0


if __name__ == "__main__":
    certify(*(int(value) for value in sys.argv[1:]))
