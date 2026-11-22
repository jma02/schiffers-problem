"""Sample the unrestricted forward phase for odd-dimensional hard balls."""
import math
import numpy as np


def forward_phase(size, dimension):
    p = (dimension-1)//2
    alpha = p-.5
    stop = int(size + 9*size**(1/3) + 24)
    depth = stop + p + 35
    j = [0., 1.]
    for n in range(depth, 0, -1):
        j.append((2*n+1)*j[-1]/size-j[-2])
        if abs(j[-1])>1e175:
            j = [element*1e-140 for element in j]
    j = np.array(j[::-1][:stop+p+1])
    j0, j1 = np.sin(size)/size, np.sin(size)/size**2-np.cos(size)/size
    j *= j0/j[0] if abs(j0)>abs(j1) else j1/j[1]
    h = [-1j*np.exp(1j*size)/size, -(1+1j/size)*np.exp(1j*size)/size]
    for n in range(1,stop+p):
        h.append((2*n+1)*h[-1]/size-h[-2])
    weighted = []
    c = 1.
    for l in range(stop):
        n = l+p-1
        b = (l*j[n]/size-j[n+1])/(l*h[n]/size-h[n+1])
        weighted.append((l+alpha)*c*b)
        c *= (l+2*alpha)/(l+1)
    value = sum(weighted)
    return value.imag/max(1e-300,sum(abs(x) for x in weighted))


if __name__=='__main__':
    grid = np.concatenate([np.geomspace(.3,4,24), np.linspace(4.1,120,800)])
    for n in [5,9,13]:
        values = np.array([forward_phase(x,n) for x in grid])
        brackets = np.flatnonzero(values[:-1]*values[1:]<=0)
        print(n, 'normalized imaginary range', min(values), max(values),
              'brackets', [(round(grid[i],3),round(grid[i+1],3)) for i in brackets])
