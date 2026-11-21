"""Explore vertical escape paths for the ellipse with an axial zero."""
import numpy as np
from front_ray_certificate import B, P, initialize
from front_ray_search import green


if __name__=='__main__':
    src,C=initialize()
    for xi in (.2,.4,.6,.75,.85,.92,.96,1.):
        y0=B*np.sqrt(1-xi**2)
        t=np.r_[np.linspace(.0001,.1,8),np.linspace(.11,3,101),np.linspace(3.05,10,50),np.linspace(10.1,50,20)]
        pts=np.column_stack((np.full(len(t),xi),y0+t))
        worst=[1e8,1e8]
        for phi in np.linspace(0,np.pi,13):
            k=3.75+.5*np.cos(phi)
            w=green(pts,src,k)@(np.cos(np.arange(P+1)*phi)@C)
            u=np.exp(-1j*k*(y0+t))+w
            worst[0]=min(worst[0],np.min((1-abs(w))/np.minimum(t,1)))
            worst[1]=min(worst[1],np.min(abs(u)/np.minimum(t,1)))
        print(xi,worst,flush=True)
