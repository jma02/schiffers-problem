"""Exploratory one-column pressure test for an eccentric pair of Dirichlet balls."""
from functools import lru_cache
import numpy as np
from numpy.polynomial import legendre
import cosine_polar_sphere_experiment as data


nodes, weights = legendre.leggauss(64)
angles = np.r_[nodes, 1, -1]
orders = np.arange(21)
leg = legendre.legvander(angles, len(orders) - 1)


@lru_cache(maxsize=512)
def pattern(radius):
    return leg @ np.array([1j*(2*l+1)*j/(j+1j*y)
                           for l,(j,y,_) in enumerate(data.channels(radius,len(orders)))])


def jzero(x):
    # |x|<4 for the sweep. Taylor error <1e-15 after order 16.
    term = np.ones_like(x)
    value = term.copy()
    for j in range(1, 19):
        term *= -x*x/(4*j*j)
        value += term
    return value


def minimum(a, b, offsets):
    axial, lateral = np.asarray(offsets).T
    s = nodes[None,:]
    axial = axial[:,None]
    u = np.exp(1j*axial)
    v = np.exp(1j*axial*s)
    h = jzero(lateral[:,None]*np.sqrt(1-s*s))
    fd, fk = pattern(a), pattern(b)
    fd_s, fk_s = fd[:-2], fk[:-2]
    delta_forward = fd[-2]-fk[-2]
    delta_back = fd[-1]-u[:,0]**2*fk[-1]
    diagonal = (fd_s-u/v*h*fk_s)*np.conj(fd_s)
    opposite = fd_s*fd_s[::-1]+u*u*fk_s*fk_s[::-1]
    opposite -= u*h*(v*fd_s*fk_s[::-1]+fk_s*fd_s[::-1]/v)
    trace = (-4*np.pi*delta_forward+4j*np.pi*(diagonal @ weights)).real
    polar = -4*np.pi*delta_back-2j*np.pi*(opposite @ weights)
    return (trace-np.abs(polar))/2


if __name__ == "__main__":
    print("concentric check", minimum(3.5,1.3,[(0,0)]))
    for a in [2.,2.6,2.9,3.,3.14,3.3]:
        best = (1e3,None)
        for b in np.linspace(.2,a-.07,28):
            offsets = [(r*np.cos(t),r*np.sin(t))
                       for r in np.linspace(0,a-b,11)
                       for t in np.linspace(0,np.pi,15)]
            values = minimum(a,b,offsets)
            i = np.argmin(values)
            if values[i] < best[0]:
                best = (values[i], (b, *offsets[i]))
        print(a,best)
