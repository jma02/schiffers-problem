"""Survey the variational ellipsoid; the certificate is separate."""
from math import factorial, sin, cos
from pathlib import Path
import sys
import numpy as np


def polys(a, radii, mus, order=12):
    js=[]
    ms=[cos(a)/a,cos(a)/a**2+sin(a)/a]
    for l in range(1,order):
        ms.append((2*l+1)*ms[-1]/a-ms[-2])
    for l in range(order+1):
        z=a**l
        for m in range(1,2*l+2,2):
            z/=m
        jl=z
        for n in range(15):
            z*=-a*a/(2*(n+1)*(2*l+2*n+3))
            jl+=z
        js.append(jl)
    A=np.asarray(ms)/np.asarray(js)
    P=np.polynomial.legendre.legvander(mus,order).T
    H=np.array([sum(factorial(l+j)/(factorial(j)*factorial(l-j)*2**j)
                    *(1j/radii)**j for j in range(l+1))/radii for l in range(order+1)])
    return A,P,H


def survey(a,R):
    radii=np.linspace(R,10,51)
    mus=np.linspace(-1,1,121)
    A,P,H=polys(a,radii,mus)
    kernel=H[:,:,None]*P[:,None,:]
    plane=np.exp(-1j*radii[:,None]*(1-mus))
    best=np.full(plane.shape,-100.)
    single=(-100,None)
    for eta in np.arange(max(-float(np.min(A))+.05,.01),8,.06):
        weights=(2*np.arange(len(A))+1)/(A+eta)
        center=(-1+1j*eta)/2*(weights@kernel.reshape(len(A),-1)).reshape(plane.shape)
        rad=np.sqrt((1+eta**2)*sum(weights)*(weights@abs(H)**2))/2
        gap=abs(plane+center)-rad[:,None]
        single=max(single,(np.min(gap),eta))
        best=np.maximum(best,gap)
    i,j=np.unravel_index(np.argmin(best),best.shape)
    return float(np.min(best)), (radii[i],mus[j]),single


def shifted(a,R,etas,shifts):
    radii=np.linspace(R-2,12,308)
    mus=np.linspace(-1,1,241)
    A,P,H=polys(a,radii,mus)
    kernel=H[:,:,None]*P[:,None,:]
    plane=np.exp(-1j*radii[:,None]*(1-mus))
    best=np.full(plane.shape,-100.)
    for eta in etas:
        if min(A+eta)<=0: continue
        weights=(2*np.arange(len(A))+1)/(A+eta)
        center=(-1+1j*eta)/2*(weights@kernel.reshape(len(A),-1)).reshape(plane.shape)
        rad=np.sqrt((1+eta**2)*sum(weights)*(weights@abs(H)**2))/2
        best=np.maximum(best,abs(plane+center)-rad[:,None])
    bad=best<0
    z=radii[:,None]*mus
    transverse=radii[:,None]*np.sqrt(1-mus**2)
    if bad.any():
        length=max(a,z[bad].max())-min(-a,z[bad].min())
        radius=max(a,transverse[bad].max(),radii[0])
        eig=[(root/radius)**2+(j*np.pi/length)**2
             for root in [2.4048255,3.8317059,3.8317059] for j in range(1,4)]
        print('cylinder',round(z[bad].min(),3),round(z[bad].max(),3),round(radius,3),
              'lambda3',round(sorted(eig)[2],4),end=' ')
    choices=[]
    for s in shifts:
        mask=radii[:,None]**2+s*s-2*s*mus*radii[:,None]>=R*R
        worst=np.min(np.where(mask,best,100))
        i,j=np.unravel_index(np.argmin(np.where(mask,best,100)),best.shape)
        choices.append((worst,s,radii[i],mus[j]))
    return max(choices)


if __name__=='__main__':
    R=float(sys.argv[1]) if len(sys.argv)>1 else 4.49
    for a in np.arange(1.75,2.31,.05):
        print(f'{a:.2f}',shifted(a,R,np.arange(.6,5,.12),np.arange(.1,1.91,.05)),flush=True)
