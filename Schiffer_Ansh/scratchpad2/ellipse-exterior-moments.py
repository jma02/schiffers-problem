"""Lower-bound ellipse eigenvalues using rectangle resolvent tests supported in the corners."""
from sys import argv
import numpy as np


def corner_cells(h):
    return [(i,j) for i in range(h) for j in range(h) if i*i+j*j>=h*h]


def contributions(h, highest, a, b, k):
    cells = corner_cells(h)
    p=np.arange(1+a,highest+1,2)
    q=np.arange(1+b,highest+1,2)
    def integrals(orders):
        z=orders*np.pi/2
        grid=np.arange(h+1)/h
        return np.diff(np.cos((1-grid[:,None])*z), axis=0)/z
    px,qy=integrals(p),integrals(q)
    coeff=np.asarray([2*h*(px[i,:,None]*qy[j]).flatten() for i,j in cells])
    ev=(np.pi**2*(p[:,None]**2/4+q**2)).flatten()
    upper=(coeff/(ev-k*k))@coeff.T
    # Every skipped mode has p or q >highest. The Gram matrix of the full
    # orthonormal family of disjoint normalized indicator tests is I.
    upper += (np.eye(len(cells))-coeff@coeff.T)/(np.pi**2*(highest+1)**2/4-k*k)
    return upper, np.sum(ev<k*k)


def show(h,highest,k):
    total=0
    for a in range(2):
        for b in range(2):
            g,rect=contributions(h,highest,a,b,k)
            ev=np.linalg.eigvalsh(g)
            count=np.sum(ev<0)
            print('parity',a,b,'rectangle-low',rect,'corner negative',count,'lowest',ev[:3])
            total+=rect-count
    print('exploratory ellipse upper count at',k, 'is',total)


if __name__=='__main__':
    for k in argv[1:]:
        show(12,50,float(k))
