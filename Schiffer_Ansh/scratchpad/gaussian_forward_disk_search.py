"""Explore forward Gaussian coincidences on nested translated physical disks."""

import math
import sys

import numpy as np

from nested_backscatter_disk_check import bessel_functions


def pattern(radius,angle,count=256):
    j,y=bessel_functions()
    phase = 2*np.pi*np.arange(count)/count
    return sum((2 if m else 1)*j(m,radius)/(j(m,radius)+1j*y(m,radius))
               *np.cos(m*(phase-angle)) for m in range(math.ceil(radius+12*radius**(1/3)+8)))


def search(R,kappa=13.,extent=2.5,step=.5):
    count = max(256, 2**math.ceil(math.log2(1.3*(extent+3)*R+70)))
    phi = 2*np.pi*np.arange(count)/count
    co,si=np.cos(phi),np.sin(phi)
    width=math.ceil(R/step)
    N=math.ceil(R*extent/step)
    wx=np.arange(-N-width,N+width+1)*step
    wy=np.arange(-2*width,2*width+1)*step
    xx=np.exp(1j*np.outer(wx,co-1))
    yy=np.exp(1j*np.outer(wy,si))
    weight=np.exp(kappa*(co-1))
    def response(r):
        return (xx*(weight*pattern(r,0,count)))@yy.T/count
    O = response(R)[width:width+2*N+1,width:3*width+1]
    results=[]
    for r in sorted(set([1.,2.,R/4,R/2,3*R/4,7*R/8])):
        inner=response(r)
        best=None
        for cy in np.arange(-R+r+step,step/2, max(1.,step)):
            for cx in np.arange(-R+r+step,R-r, max(1.,step)):
                if np.hypot(cy,cx)+r>R-step/4:continue
                a=width-round(cx/step);b=width-round(cy/step)
                D=O-inner[a:a+2*N+1,b:b+2*width+1]
                h=[D[:-1,:-1],D[1:,:-1],D[1:,1:],D[:-1,1:]]
                crossed=np.any([(xx.real>0) != (h[0].real>0) for xx in h[1:]],axis=0)
                crossed &= np.any([(xx.imag>0) != (h[0].imag>0) for xx in h[1:]],axis=0)
                ii,jj=np.where(crossed)
                if not len(ii):continue
                ang=sum(np.angle(h[(i+1)%4][ii,jj]/h[i][ii,jj]) for i in range(4))
                for i,j in zip(ii[abs(ang)>3],jj[abs(ang)>3]):
                    X=(i-N+.5)*step;Y=(j-width+.5)*step
                    g=abs(Y-cy)-r
                    if g>0 and (best is None or g>best[0]):
                        best=(g,cx,cy,X,Y)
                    if g>np.sqrt(kappa) and X**2+Y**2<R**2:
                        results.append((g,r,cx,cy,X,Y))
        print('outer',R,'inner',r,'best (clearance,xcenter,ycenter,X,Y)',best,flush=True)
    print('top with focus inside',sorted(results,reverse=True)[:5],flush=True)


if __name__=='__main__':
    search(*[float(a) for a in sys.argv[1:]])
