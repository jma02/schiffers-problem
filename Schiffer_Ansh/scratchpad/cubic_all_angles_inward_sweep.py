"""Numerical incidence sweep of one or several paths ending at Laurent folds.

For each angle the PDE uses a single plane wave. Linear algebra groups
different trials as independent right-hand sides. No probability is used.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys
import numpy as np
from numpy.polynomial import chebyshev as cheb,legendre
from critical_ray_scalar_reflection import m,entire_one


def kernel_axes(z,z0,src,k=16):
    w=k*np.sqrt((z[:,None]-src)*(z0-src).conj())
    r=abs(w)
    delta=w-r
    if np.max(abs(delta)/r)>.93:
        raise ValueError("real-radius Taylor base too far from complex target")
    # Propagate J and Y independently; conjugation only affects the argument.
    h=m.bessel_real("j0",r)+1j*m.bessel_real("y0",r)
    h1=m.bessel_real("j1",r)+1j*m.bessel_real("y1",r)
    val=np.stack((h,h.conj()))
    nxt=-delta*np.stack((h1,h1.conj()))
    total=val+nxt
    old=np.zeros_like(val)
    scaled=delta/r
    d2=delta**2
    for j in range(135):
        term=-(scaled*(j+1)**2*nxt+d2*val+scaled*d2*old)/((j+2)*(j+1))
        total+=term
        old,val,nxt=val,nxt,term
    return .25j*total[0],.25j*total[1].conj()


def fit(n,angles):
    outer,_=m.geometry(16)
    src=.9*outer.frame(m.directions(n))[0]
    wall=outer.frame(m.directions(2*n))[0]
    kr=16*abs(wall[:,None]-src)
    phi=.25*(1j*m.bessel_real("j0",kr)-m.bessel_real("y0",kr))
    inc=np.exp(16j*np.real(wall[:,None]*np.exp(-1j*angles)))
    coeff=np.linalg.lstsq(phi,inc,rcond=1.5e-14)[0]
    print("sources, incidence columns, max source l1, collocation max RMS",n,len(angles),
          np.sum(abs(coeff),axis=0).max(),np.sqrt(np.mean(abs(phi@coeff-inc)**2,axis=0)).max(),flush=True)
    return outer,src,coeff


def reflected(outer,src,coeff,angles,tc,delta=0,bend=0,degree=60,modal=False,all_axes=False,k=16):
    T=-np.log(abs(tc))
    ang=np.angle(tc)
    # Distinct wall normal and interior detour, common terminal critical point.
    def coord(v,sign):
        theta=ang+delta*(1-v)+bend*v*(1-v)
        theta_prime=-delta+bend*(1-2*v)
        t=np.exp(sign*T*v+1j*theta)
        # sign times derivative with respect to v, matching x=Xplus−x0, h=x0−Xminus.
        return outer.f(t),(T+sign*1j*theta_prime)*t*outer.fp(t)
    t=np.cos(np.pi*np.arange(degree+1)/degree)
    v=(1+t)/2
    u,w=legendre.leggauss(degree+4)
    u=v[:,None]*(1+u)/2
    w=v[:,None]*w/2
    z0=coord(0,1)[0]
    zp=coord(v,1)[0]
    zm=z0-coord(v,-1)[0]
    zpu,dpu=coord(u,1)
    zmu,dmu=coord(u,-1)
    zmu=z0-zmu
    hn,hm=kernel_axes(zp,z0,src,k)
    dirs=np.exp(1j*(2*np.pi*np.arange(512)/512 if modal else angles))
    left=np.exp((k*.5j)*(zp[:,None]*dirs.conj()+z0.conjugate()*dirs))
    right=np.exp((k*.5j)*(z0*dirs.conj()+zp[:,None].conj()*dirs))
    if modal:
        left=np.fft.ifft(left,axis=1)[:,angles%512]
        right=np.fft.ifft(right,axis=1)[:,angles%512]
    left=left-hn@coeff
    right=right-hm@coeff
    zp=zp-z0
    zpu=zpu-z0
    phi=cheb.chebvander(t,degree)
    pu=cheb.chebvander(2*u-1,degree)
    def integrals(x,y,xu,yu,xp,yp,scale):
        a=scale*w*xp*y[:,None]*entire_one(scale*(x[:,None]-xu)*y[:,None])
        b=scale*w*yp*x[:,None]*entire_one(scale*(y[:,None]-yu)*x[:,None])
        return np.einsum("ij,ijn->in",a,pu),np.einsum("ij,ijn->in",b,pu)
    a,b=integrals(zp,zm.conj(),zpu,zmu.conj(),dpu,dmu.conj(),k**2/4)
    apl=np.linalg.solve(phi,left-left[-1])
    apr=np.linalg.solve(phi,right-right[-1])
    bpl=np.linalg.solve(phi+b,-(phi+a)@apl)
    bpr=np.linalg.solve(phi+b.conj(),-(phi+a.conj())@apr)
    a,b=integrals(zm,zm.conj(),zmu,zmu.conj(),dmu,dmu.conj(),-k**2/4)
    ret=(phi+a)@bpr+(phi+b)@bpl
    out=np.linalg.solve(phi,ret-ret[-1])
    return np.stack((apl,apr,bpl,bpr,out)) if all_axes else out


def evaluate(row,samples=600):
    q=np.zeros_like(row)
    for i in range(len(row)-1,1,-1):
        following=q[i+1] if i+1<len(q) else 0
        q[i-1]=4*row[i]-2*q[i]-following
    q[0]=2*row[1]-q[1]-q[2]/2
    v=np.linspace(0,1,samples+1)
    vals=abs(cheb.chebvander(2*v-1,len(q)-1)@q)
    mini=vals.min(axis=0)
    deriv=2*abs(cheb.chebval(1,cheb.chebder(row)))
    quality=np.minimum(mini,deriv)
    return mini,deriv,quality,v[np.argmin(vals,axis=0)]


def scan(n,na,degree):
    angles=2*np.pi*np.arange(na)/na
    outer,src,co=fit(n,angles)
    a,b,c=outer.harmonics
    roots=sorted(np.roots([2,0,-a,-2*b,-3*c]),key=abs,reverse=True)
    all_scores=[]
    for branch,delta,bend in [(0,0,0),(0,.18,0),(0,-.18,0),(1,0,0),(2,0,0),(3,0,0)]:
        try:
            row=reflected(outer,src,co,angles,roots[branch],delta,bend,degree)
        except ValueError as error:
            print("skipped",branch,error,flush=True)
            continue
        lo,dv,score,where=evaluate(row)
        j=np.argmin(score)
        print("root, delta, worst |U/v|, worst |U'(1)|, worst angle/pi, fraction",
              branch,delta,lo.min(),dv.min(),angles[j]/np.pi,where[j],
              "coefficient tail",np.max(abs(row[-4:])),flush=True)
        if branch==3 and np.max(abs(row[-4:]))>1e-5:
            continue
        all_scores.append(score)
        best=np.max(all_scores,axis=0)
        j=np.argmin(best)
        print("combined minimum, worst angle/pi",best[j],angles[j]/np.pi,flush=True)
    return angles,np.asarray(all_scores)


if __name__=="__main__":
    n,na,degree=map(int,sys.argv[1:4])
    scan(n,na,degree)
