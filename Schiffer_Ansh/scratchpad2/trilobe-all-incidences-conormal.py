"""Rigorous conormal cylinder on a FIXED trilobe, k=8, for every incident direction."""
import argparse
import json
import math
from pathlib import Path
import sys
import numpy as np

try:
    from flint import arb,acb,ctx
except ModuleNotFoundError:
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'.publication'/'beam-validation-deps'))
    from flint import arb,acb,ctx

ctx.prec=140;pi=arb.pi(); I=acb(0,1); R=arb(3)/25
low_frequency=globals().get('LOW_FREQUENCY',False) or '--k67' in sys.argv
k=arb(67)/10 if low_frequency else arb(8)
bank='trilobe-incidence-67-coeffs.json' if low_frequency else 'trilobe-incidence-coeffs.json'
src=json.loads(Path(__file__).with_name(bank).read_text())
N=src['radial_degree']; M=src['incident_degree']; A=325
C={}
for fam in ('cos','sin'):
    C[fam]=[[acb(float.fromhex(x),float.fromhex(y)) for x,y in zip(re,im)] for re,im in zip(src[fam+'_re'],src[fam+'_im'])]


def hankel(z,N):
    z=arb(z); h=[acb(z.bessel_j(j),z.bessel_y(j)) for j in (0,1)]
    c=2/z
    for j in range(1,N): h.append(j*c*h[-1]-h[-2])
    return h


base=hankel(k,N); scale=[(1-R)**n/base[n] for n in range(N+1)]
def cosine_tail(B,n,j):
    return 2*B*(n+1)**j*(-arb(n+1)/2).exp()/(1-(-arb(1)/2).exp()*(arb(n+2)/(n+1))**j)


def check_envelopes(nodal_bound=None):
    s=arb(1)/2;e=R*(3*s).cosh();zmin=k*(1-e);y=k*e
    H=[2*y.exp()+2/(pi*zmin)]*2
    for n in range(1,N+1):H.append(2*n/zmin*H[-1]+H[-2])
    f=(k*(1+e)*s.cosh()).exp();q=k*s.cosh()*f
    for n in range(N+1):
        B=sum(abs(C[fam][n][m]) for fam in ('cos','sin') for m in range(M+1))*abs(scale[n])*(n*s).cosh()
        f+=B*H[n];q+=k/2*B*(H[abs(n-1)]+H[n+1])
    tf=[cosine_tail(f,A,j) for j in range(3)]; tq=cosine_tail(q,A,0)
    # At real theta only the *incident plane* has d-orders beyond M.
    x=k/2*(1+R)
    tj=2*x**(M+1)/math.factorial(M+1)/(1-x/(M+2))
    tqm=k*(x**M/math.factorial(M)/(1-x/(M+1))+tj/2)
    delta=tq+(2*A+1)*tqm
    print('radiation/real incidence tails',float(tj.upper()),float(tqm.upper()),'rectangle tail for Q',float(delta.upper()),flush=True)
    assert tj<arb(1)/10**17 and tqm<arb(1)/10**15 and delta<arb(1)/10**12
    residual=arb(1)/10**9 if nodal_bound is None else arb(nodal_bound)
    F=[3*A**j*(residual+tf[0])+tf[j] for j in range(3)]
    err=2481*F[0]+358*F[1]+arb(331)/1000*F[2]
    print('physical radial transfer error',float(err.upper()),flush=True)
    return err,tj,tqm


DEN=2**27; GRID=DEN**2
EPS=arb(281)/DEN
def rounded(x):
    v=round(float(x)*DEN)
    assert abs(x-arb(v)/DEN)<arb(1)/DEN
    return v


def incidence_grid(nd):
    d=pi/nd
    return [[np.array([rounded((m*j*d).cos() if fam==0 else (m*j*d).sin()) for j in range(2*nd)],dtype='int64') for m in range(M+1)] for fam in (0,1)]


def row(j,nt,tt,jtail,qtail):
    th=j*pi/nt; r=1+R*(3*th).cos();xy=hankel(k*r,N+1)
    # The real J_m sequence is separately evaluated: high-order upward real recurrence can cancel.
    J=[(k*r).bessel_j(m) for m in range(M+2)]
    dH=[(n*xy[n]/r-k*xy[n+1])*scale[n] for n in range(N+1)]
    qsum=np.zeros((2,tt.shape[2]),dtype='int64'); err=arb(0); qb=[0,0]
    for z,fam in enumerate(['cos','sin']):
        ang=[(n*th).cos() if not z else (n*th).sin() for n in range(N+1)]
        Hvals=[scale[n]*xy[n]*ang[n] for n in range(N+1)]
        Qvals=[dH[n]*ang[n] for n in range(N+1)]
        cm=[]
        for m in range(M+1):
            p=I**m*(1+(m>0))*ang[m]
            f=p*J[m]+sum(C[fam][n][m]*Hvals[n] for n in range(N+1))
            q=p*(m*J[m]/r-k*J[m+1])+sum(C[fam][n][m]*Qvals[n] for n in range(N+1))
            err+=abs(f);cm.append((rounded(q.real),rounded(q.imag)))
        ca=np.array(cm,dtype='int64').T
        for l in (0,1): qb[l]+=sum(abs(int(v)) for v in ca[l]);assert qb[l]<200*DEN
        qsum+=ca@tt[z]
    assert err+jtail<arb(1)/10**9,(j,err)
    assert np.max(np.abs(qsum))<52*GRID
    # Each component error <= [2(M+1)+200]/DEN + tail < EPS.
    assert arb(2*(M+1)+200)/DEN+qtail<EPS
    return qsum,float(err.upper())


def maxsecond(z):
    # all coordinates of input samples <=52*GRID, so <=416*GRID for the sum, inside signed 64 bits
    return int(np.max(abs(z[0])+abs(z[1])))


def run(nt=1152,nd=1320,start=0,stop=None):
    assert 416*GRID<2**63 and 200*DEN*(DEN+1)<2**63
    err,jtail,qtail=check_envelopes(); h=pi/nt;g=pi/nd
    lt=1-arb(5)/24*(A*h)**2-(M*g)**2/8;ld=1-arb(5)/24*(M*g)**2-(A*h)**2/8
    assert lt>0 and ld>0
    tiny=arb(1)/10**12
    Ct=(1250+4*tiny/h**2)/lt;Cd=(1250+4*tiny/g**2)/ld
    inter=(h*h*Ct+g*g*Cd)/8+2*tiny
    print('bilinear error',float(inter.upper()),'physical positive margin',float((arb(1)/100-2*EPS-inter-err).lower()),flush=True)
    assert arb(1)/100-2*EPS-inter-err>arb(4)/1000
    tt=np.array(incidence_grid(nd),dtype='int64'); phaseflip=(-np.arange(2*nd))%(2*nd)
    older=previous=None; stop=min(nt,nt if stop is None else stop); worst=0.; best=1e6
    for j in range(start,stop+1):
        qr,er=row(j,nt,tt,jtail,qtail);worst=max(worst,er)
        dd=maxsecond(np.roll(qr,1,axis=1)-2*qr+np.roll(qr,-1,axis=1));assert arb(dd)/GRID+8*EPS<1250*g**2
        if older is not None:
            dd=maxsecond(older-2*previous+qr);assert arb(dd)/GRID+8*EPS<1250*h**2
        if j==1 or j==nt:
            center,near=(previous,qr) if j==1 else (qr,previous)
            dd=maxsecond(near[:,phaseflip]-2*center+near);assert arb(dd)/GRID+8*EPS<1250*h**2
        if previous is not None:
            extent=np.stack([previous,qr,np.roll(qr,-1,axis=1),np.roll(previous,-1,axis=1)])
            pos=np.min(extent,axis=0); neg=-np.max(extent,axis=0)
            max_component=np.maximum(pos.max(axis=0),neg.max(axis=0))
            # Four further lower projections (±Re±Im)*7/10 are strictly subunit.
            # Scaling after division avoids integer overflow on large local pressure.
            for sign in (-1,1):
                proj=extent[:,0,:]+sign*extent[:,1,:]
                raw=np.maximum(np.min(proj,axis=0),-np.max(proj,axis=0))
                max_component=np.maximum(max_component,7*(raw//10))
            low=int(np.min(max_component))
            assert 100*low>GRID,(j,low/GRID);best=min(best,low/GRID)
        previous,older=qr,previous
        if j%80==0 or j==stop: print('theta row',j,'residual sum',worst,'min component projection',best,flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--start',type=int,default=0);ap.add_argument('--stop',type=int);ap.add_argument('--k67',action='store_true');args=ap.parse_args();run(start=args.start,stop=args.stop)
