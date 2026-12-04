"""Arb verification of the pressure-zero birth on r=1+t cos(3θ), k=8. Requires python-flint."""
import argparse
import json
import math
import sys
from pathlib import Path

try:
    from flint import acb, arb, ctx
except ModuleNotFoundError:
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'.publication'/'beam-validation-deps'))
    from flint import acb, arb, ctx

ctx.prec=140
ii=acb(0,1)
pi=arb.pi()
source=json.loads(Path(__file__).with_name('trilobe-pressure-coeffs.json').read_text())
N=source['degree']; K=source['modes']; k=8
C=[[acb(float.fromhex(re),float.fromhex(im)) for re,im in zip(r,i)] for r,i in zip(source['real'],source['imag'])]
TW=arb(3)/50


def hankels(x,N):
    x=arb(x)
    h=[acb(x.bessel_j(j),x.bessel_y(j)) for j in (0,1)]
    fac=2/x
    for n in range(1,N):
        h.append((fac*n)*h[-1]-h[-2])
    return h


H0=hankels(8,N+3)


def real_derivative_bound():
    a=[[sum(m**j*abs(C[m][n]) for m in range(K+1)) for j in range(3)] for n in range(N+1)]
    utt=uww=0.
    for i in range(12):
        lo=arb(i)/100; hi=arb(i+1)/100; ss=1-lo; smin=1-hi
        hh=[abs(v) for v in hankels(8*(1-hi),N+3)]
        cth=8*(1+2*8*(1+4*hi)+8*(1+16*hi)+64*(1+4*hi)**2)
        cww=8*(8*TW+64*TW**2)
        for n,(a0,a1,a2) in enumerate(a):
            d0=ss**n*a0
            d1=ss**n*(a1+(n*TW/smin)*a0)
            d2=ss**n*(a2+2*n*TW/smin*a1+(n*TW/smin+n*n*TW**2/smin**2)*a0)
            b=[]
            for j in (1,2,3):
                b.append(arb(4)**j*sum(math.comb(j,l)*hh[abs(n-j+2*l)] for l in range(j+1))/abs(H0[n]))
            cth+=d0*(b[2]*(3*hi)**2+b[1]*(9*hi+6*n*hi)+n*n*b[0]);cww+=d2*b[0]+2*d1*b[1]*TW+d0*(b[2]*TW**2+b[1]*TW)
        utt=max(utt,float(cth.upper())+1);uww=max(uww,float(cww.upper())+1)
    print('bounds for Q_thetatheta, Q_ww',utt,uww,flush=True)
    return math.ceil(utt),math.ceil(uww)


def tail(M,s,n,j=0):
    # Positive geometric majorant for 2 M sum_{m>n} m^j exp(-s m).
    return 2*M*(n+1)**j*(-s*(n+1)).exp()/(1-(-s).exp()*((arb(n+2)/(n+1))**j))


def strips():
    for param in [False,True]:
        sig=arb(2) if param else arb(1)/2
        theta=arb(0) if param else sig; w=sig if param else arb(0)
        t=TW*(1+w.cosh());eta=t*(3*theta).cosh();q=8*(1-eta);y=8*eta
        B=[2*y.exp()+2/(pi*q)]*2
        for n in range(1,N+1): B.append(2*n/q*B[-1]+B[-2])
        bound=(8*(1+eta)*theta.cosh()).exp(); qb=8*theta.cosh()*bound
        for n in range(N+1):
            # For real w, |1-t|<=1. On the pure parameter strip t=.06(1+cos w).
            sabs=arb(1) if not param else 1+t
            co=sum(abs(C[m][n])*(m*w).cosh() for m in range(K+1))
            bound+=co*sabs**n*(n*theta).cosh()*B[n]/abs(H0[n])
            qb+=co*sabs**n*(n*theta).cosh()*4*(B[abs(n-1)]+B[n+1])/abs(H0[n])
        if param:
            pw=tail(bound,sig,90); qw=tail(qb,sig,90); assert pw < arb(1)/10**16
        else:
            pth=[tail(bound,sig,325,j) for j in range(3)]; qth=tail(qb,sig,325); assert max(pth)<arb(1)/10**14
        print('analytic envelope',('w' if param else 'theta'),float(bound.upper()),flush=True)
    assert qth+651*qw<arb(1)/10**12
    return pw,pth


def cosine_modes(s,N):
    co=[arb(1),s]; c=2*s
    for n in range(1,N): co.append(c*co[-1]-co[-2])
    return co


def amplitudes(w):
    cw=w.cos();t=TW*(1+cw);ss=1-t
    cws=cosine_modes(cw,K)
    return t,[sum(C[m][n]*cws[m] for m in range(K+1))*(ss**n)/H0[n] for n in range(N+1)]


def evaluate(x,th,r,amps,cos,hh):
    phase=ii*8*r*x
    inc=phase.exp();p=inc;q=ii*8*x*inc
    for n,b in enumerate(amps):
        weight=b*cos[n]
        p+=weight*hh[n]
        q+=weight*(n/r*hh[n]-8*hh[n+1])
    return p,q


def periodic_grid(steps_theta=1152,steps_w=150,start=0,stop=None):
    assert steps_theta%3==0 and 2*steps_theta>3*325 and 2*steps_w>3*90
    stop=min(steps_w,steps_w if stop is None else stop)
    key=steps_theta//3
    theta=[pi*j/steps_theta for j in range(steps_theta+1)]
    allcos=[[(th*n).cos() for n in range(N+1)] for th in theta]
    ref=[(3*theta[j]).cos() for j in range(key+1)]
    nodal_limit=arb(12)/10**9
    row=older=None; minprojection=100.; maxre=0.
    ht=pi/steps_theta; hw=pi/steps_w
    def check_second(u,v,w,bound):
        d=(acb(u.real,u.imag)-2*acb(v.real,v.imag)+acb(w.real,w.imag))
        assert abs(d)+arb(4)/10**10<bound
    for line in range(start,stop+1):
        t,amps=amplitudes(pi*line/steps_w)
        data=[0j]*(steps_theta+1)
        for j,ct in enumerate(ref):
            r=1+t*ct; hh=hankels(8*r,N+1)
            for v in set([j,2*key-j,2*key+j]):
                if v>steps_theta: continue
                p,q=evaluate(allcos[v][1],theta[v],r,amps,allcos[v],hh)
                assert abs(p)<nodal_limit,(line,v,p)
                maxre=max(maxre,float(abs(p).upper()))
                qr=complex(float(q.real),float(q.imag)); assert abs(q-acb(qr.real,qr.imag))<arb(1)/10**10
                data[v]=qr
        for v in range(steps_theta+1):
            check_second(data[abs(v-1)],data[v],data[steps_theta-abs(steps_theta-v-1)],800*ht**2)
        if older is not None:
            for u,v,wv in zip(older,row,data):check_second(u,v,wv,8*hw**2)
        if line==1 or line==steps_w:
            for u,v in zip(row,data):
                if line==1:check_second(v,u,v,8*hw**2)
                else:check_second(u,v,u,8*hw**2)
        if row is not None:
            for j in range(steps_theta):
                v=row[j]; v=v/abs(v)
                dd=[row[j],row[j+1],data[j],data[j+1]]
                mn=min((z*v.conjugate()).real for z in dd);minprojection=min(minprojection,mn)
                # Unit normal normalization and scalar products use binary64 here. Verify each claimed lower bound in Arb instead.
                assert abs(acb(v.real,v.imag))<1+arb(1)/10**12
                for z in dd:
                    assert arb(z.real)*arb(v.real)+arb(z.imag)*arb(v.imag)>arb(4)/100
        older,row=row,data
        if line%12==0 or line==stop: print('row',line,'residual',maxre,'min projection',minprojection,flush=True)


def main():
    p=argparse.ArgumentParser();p.add_argument('--grid',action='store_true');p.add_argument('--start',type=int,default=0);p.add_argument('--stop',type=int,default=None);p.add_argument('--theta',type=int,default=1152);p.add_argument('--w',type=int,default=150);args=p.parse_args()
    pw,pt=strips();e=arb(12)/10**9
    f=[3*325**j*(3*e+4*pw+pt[0])+pt[j] for j in range(3)]
    err=2481*f[0]+358*f[1]+arb(331)/1000*f[2]
    ht=pi/args.theta; hw=pi/args.w; nt=325;nw=90; delta=arb(1)/10**12
    lt=1-arb(5)/24*(nt*ht)**2-(nw*hw)**2/8
    lw=1-arb(5)/24*(nw*hw)**2-(nt*ht)**2/8
    assert lt>0 and lw>0
    dth=(800+4*delta/ht**2)/lt;dw=(8+4*delta/hw**2)/lw
    inter=ht**2*dth/8+hw**2*dw/8+2*delta
    print('derivative transfer error',float(err.upper()),'bilinear error',float(inter.upper()),flush=True)
    assert err+inter+arb(2)/10**9<arb(4)/100
    if args.grid:periodic_grid(args.theta,args.w,args.start,args.stop)


if __name__=='__main__': main()
