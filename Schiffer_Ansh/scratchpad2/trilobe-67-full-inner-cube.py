"""Positive pressure on the complete 6.7 near field, all polar and incidence angles."""
import argparse
import math
from pathlib import Path
import runpy
import numpy as np

D = runpy.run_path(str(Path(__file__).with_name("trilobe-all-incidences-conormal.py")),
                   init_globals={"LOW_FREQUENCY":True})
arb,acb,pi,I,C,N,M,scale,hankel,k=[D[k] for k in ("arb","acb","pi","I","C","N","M","scale","hankel","k")]
from flint import acb_mat

t=arb(3)/25
height=arb(3)/2
nt,ns,nd=1152,300,660
ntcut,nscut,mcut=220,105,60
Q=D["DEN"]
G=2**20
E=arb(2*(mcut+1)+200)/Q+arb(2)/G
tiny=arb(1)/10**10


def majorant(q,y,theta_width,plane):
    H=[2*y.exp()+2/(pi*q)]*2
    for n in range(1,N+1):H.append(2*n/q*H[-1]+H[-2])
    return plane+sum(k/2*(H[abs(n-1)]+H[n+1])*abs(scale[n])*(n*theta_width).cosh()
                     *sum(abs(v) for f in ("cos","sin") for v in C[f][n]) for n in range(N+1))


def tails():
    v=arb(1)/2; eta=t*(3*v).cosh()
    th=majorant(k*(1-eta),k*eta,v,k*v.cosh()*(k*(1+eta+height)*v.cosh()).exp())
    thtail=2*th*(-(ntcut+1)*v).exp()/(1-(-v).exp())
    v=arb(1);q=k*(1-t-height*(v.cosh()-1)/2);y=k*height*v.sinh()/2
    s=majorant(q,y,arb(0),k*y.exp());stail=2*s*(-(nscut+1)*v).exp()/(1-(-v).exp())
    x=k*(1+t+height)/2
    dt=k*(x**mcut/math.factorial(mcut)/(1-x/(mcut+1))+x**(mcut+1)/math.factorial(mcut+1)/(1-x/(mcut+2)))
    trunc=thtail+(2*ntcut+1)*(stail+(2*nscut+1)*dt)
    print("tail",float(trunc.upper()),"wall, height, direction",*[float(z.upper()) for z in (thtail,stail,dt)],flush=True)
    assert trunc<tiny
    return dt


def trigs():
    d=pi/nd
    return np.array([[D["rounded"]((m*i*d).cos() if parity==0 else (m*i*d).sin()) for i in range(2*nd)]
                for parity in (0,1) for m in range(mcut+1)],dtype="float64")


def theta_slice(j,inc,dt):
    th=pi*j/nt;r0=1+t*(3*th).cos()
    ang=[[(n*th).cos() for n in range(N+1)],[(n*th).sin() for n in range(N+1)]]
    weights=acb_mat([[C[f][n][m]*ang[p][n] for p,f in enumerate(("cos","sin")) for m in range(M+1)] for n in range(N+1)])
    h0=hankel(k*r0,N+1);radial=[];reg=[]
    for i in range(ns+1):
        step=height*(1-(pi*i/ns).cos())/2;r=r0+step
        hh=h0 if i==0 else hankel(k*r,N+1)
        row=[(n*h0[n]/r0-k*h0[n+1] if i==0 else (hh[n]-h0[n])/step) for n in range(N+1)]
        radial.append([row[n]*scale[n] for n in range(N+1)])
        jr=[]
        for m in range(mcut+1):
            v=row[m].real
            if not v.rad()<arb(1)/10**12:
                v=m*(k*r0).bessel_j(m)/r0-k*(k*r0).bessel_j(m+1) if i==0 else ((k*r).bessel_j(m)-(k*r0).bessel_j(m))/step
            jr.append((1+(m>0))*I**m*v)
        reg.append([jr[m]*ang[p][m] for p in (0,1) for m in range(mcut+1)])
    modal=acb_mat(radial)*weights
    coeff=np.empty((2,ns+1,2*(mcut+1)),dtype="int64")
    for i in range(ns+1):
        for p in (0,1):
            for m in range(mcut+1):
                a=reg[i][p*(mcut+1)+m]
                if m<=M:a+=modal[i,p*(M+1)+m]
                coeff[:,i,p*(mcut+1)+m]=(D["rounded"](a.real),D["rounded"](a.imag))
    assert np.max(np.abs(coeff).sum(axis=2))<200*Q
    # A binary64 dot product of length <=122 of the exact integer factors has
    # absolute error <= 123*2^-52 * 200 Q(Q+1), before dividing by Q².
    assert arb(123)*200*(1+arb(1)/Q)/2**52 + dt < arb(1)/G
    return np.rint((coeff.astype("float64")@inc)*(G/Q**2)).astype("int64")


def signed(z):
    return np.max(abs(z[0])+abs(z[1]))


def main(start,stop):
    dt=tails();inc=trigs()
    symmetry=runpy.run_path(str(Path(__file__).with_name("trilobe-67-symmetry-defect.py")))["bound"]()
    assert symmetry<arb(1)/100000
    steps=[pi/nt,pi/ns,pi/nd];degrees=[ntcut,nscut,mcut]
    secants=[1250,250,1250]
    losses=[sum((arb(5)/24 if a==b else arb(1)/8)*(steps[b]*degrees[b])**2 for b in range(3)) for a in range(3)]
    assert all(z<1 for z in losses)
    interp=sum((h*h*bound+4*tiny)/(1-loss)/8 for h,bound,loss in zip(steps,secants,losses))+2*tiny
    print("interpolation",float(interp.upper()),"deduct incl native",float((interp+2*E+arb(462)/10**6).upper()),flush=True)
    prevprev=prev=None;minproj=2**40; worst=[0.,0.,0.]
    flip=(-np.arange(2*nd))%(2*nd)
    for j in range(start,stop+1):
        u=theta_slice(j,inc,dt)
        full=np.concatenate((u[:,1:2,:],u,u[:,-2:-1,:]),axis=1)
        sdiff=signed(full[:,:-2,:]-2*u+full[:,2:,:])
        ddiff=signed(np.roll(u,1,axis=2)-2*u+np.roll(u,-1,axis=2))
        vals=[0,sdiff,ddiff]
        if prevprev is not None: vals[0]=signed(prevprev-2*prev+u)
        if j==1 or j==nt//3:
            cen,near=(prev,u) if j==1 else (u,prev)
            ind=flip if j==1 else (flip+2*nd//3)%(2*nd)
            vals[0]=max(vals[0],signed(near[:,:,ind]-2*cen+near))
        for b in range(3):
            if b==0 and vals[b]==0: continue
            w=(arb(int(vals[b]))/G+8*E)/steps[b]**2
            worst[b]=max(worst[b],float(w.upper()))
            # After a simultaneous rotation, the exact dyadic trial differs
            # from its orbit mean by at most symmetry at each sample.
            assert w+8*symmetry/steps[b]**2<secants[b],(j,b,w)
        if prev is not None:
            # All eight corners must share a strict signed projection.
            def low(vals):
                v=np.minimum(np.minimum(vals[0][:-1],vals[0][1:]),np.minimum(vals[1][:-1],vals[1][1:]))
                return np.minimum(v,np.roll(v,-1,axis=1))
            projections=[low((sg*prev[l],sg*u[l])) for l in (0,1) for sg in (-1,1)]
            for sg in (-1,1):
                for sg2 in (-1,1):
                    z=low((sg*prev[0]+sg2*prev[1],sg*u[0]+sg2*u[1]))
                    projections.append((7*z)//10)
            best=int(np.maximum.reduce(projections).min());minproj=min(minproj,best)
        prevprev,prev=prev,u
        if j==stop or j%12==0: print("theta",j,"min signed corner",minproj/G,"max three secants",worst,flush=True)
    print("physical lower bound",float((arb(minproj)/G-interp-2*E-arb(462)/10**6).lower()),flush=True)
    if arb(minproj)/G<=interp+2*E+arb(462)/10**6:
        print("All secants passed. Some spatial cells need the companion fine check.",flush=True)
    else:
        print("All secants and all coarse spatial cells passed.",flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--start",type=int,default=0)
    ap.add_argument("--stop",type=int,default=nt//3)
    args=ap.parse_args()
    main(args.start,args.stop)
