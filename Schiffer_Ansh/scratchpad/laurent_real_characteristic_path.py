"""Real-ray characteristic reflection diagnostic, with no complex conormal samples."""
from pathlib import Path
import importlib.util
import sys

location=next(p/"gaussian-beam-nested-ovals.py" for p in Path(__file__).resolve().parents
              if (p/"gaussian-beam-nested-ovals.py").exists())
sys.path.insert(0,str(location.parent))
spec=importlib.util.spec_from_file_location("ray_ovals",location)
m=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=m
spec.loader.exec_module(m)
import numpy as np


def obtain_fit(outer,n):
    z=outer.frame(m.directions(2*n))[0]
    src=.9*outer.frame(m.directions(n))[0]
    kr=16*abs(z[:,None]-src[None,:])
    phi=.25*(1j*m.bessel_real("j0",kr)-m.bessel_real("y0",kr))
    coeff=np.linalg.lstsq(phi,np.exp(16j*z.real),rcond=2e-14)[0]
    return src,coeff


def exterior(outer,src,coef,logs,theta):
    w=np.exp(logs+1j*theta)
    z=outer.f(w)
    tangent=1j*w*outer.fp(w)
    delta=z[:,None]-src[None,:]
    dist=abs(delta)
    kr=16*dist
    h0=m.bessel_real("j0",kr)+1j*m.bessel_real("y0",kr)
    h1=m.bessel_real("j1",kr)+1j*m.bessel_real("y1",kr)
    incident=np.exp(16j*z.real)
    U=incident-.25j*h0@coef
    deriv=16j*tangent.real*incident+4j*(h1*(delta*tangent[:,None].conj()).real/dist)@coef
    return U,deriv


def compute(n,outer,src,coef):
    critical=.6742554918109668+.07812339696010268j
    T=-np.log(abs(critical))
    theta=np.angle(critical)
    l=np.linspace(0,T,n+1)
    h=T/n
    mid=(l[:-1]+l[1:])/2
    U,_=exterior(outer,src,coef,l,theta)
    Um,dth=exterior(outer,src,coef,mid,theta)
    wm=np.exp(mid+1j*theta)
    zmp=wm*outer.fp(wm)
    xp=outer.f(np.exp(l+1j*theta))
    xm=outer.f(np.exp(-l+1j*theta))
    dp=np.diff(xp)
    dm=np.diff(xm)
    idx=np.arange(n+1)
    def cell_ratio(dx,dy):
        # Integration of H_xy=−64 X′Y′H by the four-corner average.
        mu=16*dx[:,None]*dy[None,:].conj()
        return (1-mu)/(1+mu)
    plus=cell_ratio(dp,dp)
    H=np.zeros((n+1,n+1),complex)
    H[idx,idx]=U
    mean=(U[:-1]+U[1:])/2+(16*h)**2*abs(zmp)**2*Um/8
    H[idx[1:],idx[:-1]]=mean-.5j*h*dth
    H[idx[:-1],idx[1:]]=mean+.5j*h*dth
    for d in range(2,n+1):
        j=idx[:-d]; i=j+d
        H[i,j]=(H[i,j+1]+H[i-1,j])/plus[i-1,j]-H[i-1,j+1]
        H[j,i]=(H[j+1,i]+H[j,i-1])/plus[j,i-1]-H[j+1,i-1]
    def opposite_axis(axis,ratio):
        row=axis-axis[0]
        result=np.zeros(n+1,complex)
        for j in range(n):
            new=np.zeros_like(row)
            for i in range(j,-1,-1):
                new[i]=(new[i+1]+row[i])/ratio[i,j]-row[i+1]
            for i in range(j+1,n):
                new[i+1]=ratio[i,j]*(row[i+1]+new[i])-row[i]
            row=new
            result[j+1]=row[0]
        return result
    cross=cell_ratio(dp,dm)
    b=opposite_axis(H[:,0],cross)
    a=opposite_axis(H[0,:],cross.conj())
    ratio=cell_ratio(dm,dm)
    row=a.copy()
    diag=np.zeros(n+1,complex)
    for j in range(n):
        new=np.empty_like(row);new[0]=b[j+1]
        for i in range(n):
            new[i+1]=ratio[i,j]*(row[i+1]+new[i])-row[i]
        row=new; diag[j+1]=row[j+1]
    div=-diag[1:]/l[1:]
    return min(abs(div)),div[-1],div[0],max(abs(H[:,0])),max(abs(H[0,:]))


if __name__=="__main__":
    outer,_=m.geometry(16)
    count=int(sys.argv[1]) if len(sys.argv)>1 else 192
    src,coeff=obtain_fit(outer,count)
    for n in (64,128,256,512,1024):
        print(count,n,compute(n,outer,src,coeff),flush=True)
