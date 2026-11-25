"""Exploratory sound-soft front-ray quadrature on analytic ellipses."""
import sys
from pathlib import Path
import numpy as np

root=next(p for p in Path(__file__).resolve().parents if (p/'ellipse_test.py').exists())
sys.path.insert(0,str(root))
from ellipse_test import j0,y0


def green(points,sources,k):
    x=points[:,None,0]-sources[:,0]
    y=points[:,None,1]-sources[:,1]
    s=k*np.hypot(x,y)
    kernel=np.fromiter((complex(j0(float(v)),y0(float(v))) for v in s.ravel()),complex,s.size)
    return (.25j*kernel).reshape(s.shape)


def calc(b,k,n=72,fraction=.48,angle=0.):
    a=1.; f=(1-b*b)**.5
    mu=np.arctanh(b)
    sr=[f*np.cosh(fraction*mu),f*np.sinh(fraction*mu)]
    def points(m,phase,axes):
        angles=2*np.pi*(np.arange(m)+phase)/m
        return np.column_stack((axes[0]*np.cos(angles), axes[1]*np.sin(angles)))
    ss=points(n,.13,sr)
    wall=points(2*n,.28,[a,b])
    d=np.array([np.sin(angle),-np.cos(angle)])
    inc=lambda z: np.exp(1j*k*(z@d))
    g=np.linalg.lstsq(green(wall,ss,k),-inc(wall),rcond=1e-14)[0]
    check=points(3*n,.73,[a,b])
    residual=np.max(abs(green(check,ss,k)@g+inc(check)))
    p=-np.array([a*a*d[0],b*b*d[1]])/np.hypot(a*d[0],b*d[1])
    t=np.linspace(.002,2.5,301)*max(1,k/6)
    vals=green(p-t[:,None]*d,ss,k)@g
    return residual,t,vals


if __name__=='__main__':
    for b in (.65,.4,.2,.1):
        for k in (2,3,4,5,6,8,10,12,15,18,25,30):
            err,ts,v=calc(b,k,72)
            i=np.argmax(abs(v))
            print(f'{b:.2f} {k:2} max {abs(v[i]):.5f} at {ts[i]:.4f}, residual {err:.2g}',flush=True)
