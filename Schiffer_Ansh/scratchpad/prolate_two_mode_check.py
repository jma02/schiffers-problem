"""Numerical cross-check of the exact 3D confocal spheroidal example, k=f=1."""
from math import pi, sqrt

import numpy as np


def projections(degree, last, step):
    m, c, eta = 1, 1.0, .5
    degrees = list(range(degree,last+1,2))
    def link(l):
        return sqrt((l*l-m*m)/((2*l-1)*(2*l+1)))
    diag = [l*(l+1)+c*c*(link(l)**2+link(l+1)**2) for l in degrees]
    off = [c*c*link(l+1)*link(l+2) for l in degrees[:-1]]
    eigenvalues,vectors = np.linalg.eigh(np.diag(diag)+np.diag(off,1)+np.diag(off,-1))
    lam=eigenvalues[0]
    vector=vectors[:,0]
    vector*=np.sign(vector[0])
    spherical={m-1:0.,m:-sqrt(3/(8*pi))*sqrt(1-eta*eta)}
    for l in range(m,last):
        spherical[l+1]=(eta*spherical[l]-link(l)*spherical[l-1])/link(l+1)
    angular=vector@np.array([spherical[l] for l in degrees])

    # Integrate the slowly varying factor multiplying the outgoing phase,
    # using its expansion at z=80 for both value and derivative.
    start=80
    series=[1+0j]
    for l in range(1,13):
        v=0j
        for j in range(1,(l+1)//2+1):
            v+=((lam-c*c)+(m*m-1)*(j-1))*c**(2*j-2)*series[l+1-2*j]
        series.append((l*(l-1)*series[l-1]-v)/(2j*l))
    w=sum(s/start**l for l,s in enumerate(series))
    derivative=sum(-l*s/start**(l+1) for l,s in enumerate(series))
    def rhs(z,state):
        z2=z*z-c*c
        potential=(lam-c*c)/z2+(m*m-1)*c*c/z2**2
        u,du=state
        return np.array([du,potential*u-2j*du])
    state=np.array([w,derivative])
    z=start
    results=[]
    for end in (5,4):
        segments=round((z-end)/step)
        h=(end-z)/segments
        for i in range(segments):
            t=z+i*h
            a=rhs(t,state)
            b=rhs(t+h/2,state+h*a/2)
            c1=rhs(t+h/2,state+h*b/2)
            e=rhs(t+h,state+h*c1)
            state+=h*(a+2*b+2*c1+e)/6
        phase=np.exp(1j*(end-(degree+1)*pi/2))
        u=state[0]*phase
        derivative_u=(state[1]+1j*state[0])*phase
        hard=derivative_u-end*u/(end*end-c*c)
        results.append([4*pi*1j*angular*u.real/u,4*pi*1j*angular*hard.real/hard])
        z=end
    return lam,angular,np.array(results[::-1])


if __name__=="__main__":
    for degree in (1,2):
        coarse=projections(degree,19,.05)
        lam,angular,far=projections(degree,29,.025)
        print("degree, angular eigenvalue, incident angular coupling",degree,lam,angular)
        for j,label in enumerate(("soft","hard")):
            print(label,"physical coefficient at ka=4,5",far[:,j])
            print("absolute separation, coarse/fine change",
                  abs(far[1,j]-far[0,j]),max(abs(far[:,j]-coarse[2][:,j])))
