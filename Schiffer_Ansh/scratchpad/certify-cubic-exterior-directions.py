"""Certify one fixed exterior network for a continuum of incident directions."""
import importlib.util
import json
import math
import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("verified",HERE/"certify-cubic-exterior-network.py")
v=importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)
arb,acb=v.arb,v.acb
SCALE=.01
ORIGINAL='--original' in sys.argv
DELTA=.0007 if ORIGINAL else .00135
BETA=DELTA/SCALE
ORDER=5
w=BETA**np.arange(ORDER+1)


def phases(points):
    # Taylor coefficients with beta=100*alpha.
    z=v.unit_exp(16*points.real)
    terms=[None]
    for j in range(1,ORDER+1):
        coord=points.imag if j%2 else points.real
        terms.append(16j*((-1)**(j//2))*coord*SCALE**j/math.factorial(j))
    out=[z]
    for j in range(1,ORDER+1):
        out.append(sum(l*terms[l]*out[j-l] for l in range(1,j+1))/j)
    return np.stack(out,axis=-1)


def trial_values(trial,c,pts,connector=False):
    incident=phases(pts)
    fields=[]
    for i in range(ORDER+1):
        trial.coeff=c[i]
        # Extract the common outgoing monopole sum using the native evaluator.
        trial0=trial.at(pts,connector=connector)
        fields.append(trial0 if i==0 else trial0+(incident[...,i]-incident[...,0]))
    return np.stack(fields,axis=-1)


def continuous(f,strip,maxmod,node_error,scattered=None,plane_error=0,weights=None):
    # Last two axes are angular sample, Taylor coefficient.
    weights=w if weights is None else weights
    nxt=np.roll(f,-1,axis=-2)
    a,b=f[...,0],nxt[...,0]; dv=b-a
    mix=np.clip(-np.real(a*np.conj(dv))/np.maximum(abs(dv)**2,1e-40),0,1)
    mid=a+mix*dv
    normal=np.conj(mid/np.maximum(abs(mid),1e-30))
    left=np.real(f*normal[...,None]); right=np.real(nxt*normal[...,None])
    lower=np.minimum(left[...,0],right[...,0])
    for i in range(1,ORDER+1):
        if i%2==1:
            loss=np.maximum(abs(left[...,i]),abs(right[...,i]))
        else:
            loss=np.maximum(0,-np.minimum(left[...,i],right[...,i]))
        lower-=weights[i]*loss
    sec=abs(nxt+np.roll(f,1,axis=-2)-2*f)@weights
    worst=np.maximum.reduce([np.roll(sec,j,axis=-1) for j in range(-4,4)])
    step=2*np.pi/f.shape[-2]
    lower-=1.856*worst
    for err in [3600*maxmod*(step/strip)**10,plane_error]:
        lower-=np.asarray(err)[...,None]
    if scattered is not None:
        nxt=np.roll(scattered,-1,axis=-2)
        sup=np.maximum(abs(scattered),abs(nxt))@weights
        d2=abs(nxt+np.roll(scattered,1,axis=-2)-2*scattered)@weights
        worst_d2=np.maximum.reduce([np.roll(d2,j,axis=-1) for j in range(-4,4)])
        # Using the fixed outgoing strip .06, independent of the radius.
        alternate=1-sup-1.856*worst_d2-3600*800*(step/.06)**10
        lower=np.maximum(lower,alternate)
    return np.min(lower,axis=-1)-10*node_error-2e-12


def subbands(f,scatter,radius,number=64):
    half=BETA/number; powers=half**np.arange(ORDER+1); lower=10
    for j in range(number):
        center=(2*j+1-number)*half
        if scatter is None:
            bound=continuous(shifted(f,center),1/128,550,1.4e-10,None,
                             plane_remainder(radius),powers)
        else:
            bound=continuous(shifted(f,center),min(.06,8/(16*radius)),26000,9.3e-8,
                             shifted(scatter,center),plane_remainder(radius),powers)
        lower=min(lower,bound)
    return lower


def shifted(data,c):
    out=np.zeros_like(data)
    for j in range(ORDER+1):
        for i in range(j+1):
            out[...,i]+=math.comb(j,i)*c**(j-i)*data[...,j]
    return out


def plane_remainder(radius):
    x=16*np.asarray(radius)
    # Sixth complete Bell polynomial with every argument bounded by x.
    return DELTA**6*(x+x*x*(31+x*(90+x*(65+x*(15+x)))))/720


def coefficient_rows(trial):
    raw=json.loads((HERE/'cubic-angular-derivative-trials.json').read_text())
    assert raw['scale']=='0.01'
    c=[trial.coeff.copy()]+[np.array([complex(float.fromhex(x),float.fromhex(y)) for x,y in row])
                            for row in raw['coefficients']]
    for cs,cap in zip(c,[556,73,12,1,.07,.004]):
        assert sum(abs(v.from_dyadic(z)) for z in cs)<cap
    return c


def run():
    trial=v.Trial(); roots=v.angular_nodes(v.N)
    c=coefficient_rows(trial)
    wall,unit=v.network_input(roots)
    zw=np.array([v.midpoint(z,arb('2e-15')) for z in wall[::4]])
    # These three boundary functions are the exact incident Taylor columns,
    # up to phase evaluation error bounded alongside the scalar trial.
    test=trial_values(trial,c,zw)
    res=np.sqrt(np.mean(abs(test)**2,axis=0))+8.7e-11
    budget=1340*(res@w+plane_remainder(2.525)+2e-22)
    print('boundary RMS bounds',res,'physical error',budget,flush=True)
    limits=[]
    for j in range(1,11):
        pts=np.array([v.midpoint(((10-j)*z+j*arb('2.7')*u)/10,arb('2e-15'))
                      for z,u in zip(wall,unit)])
        fields=trial_values(trial,c,pts)
        low=continuous(fields,1/128,550,1e-10)-budget-plane_remainder(2.7)
        if low<0: low=subbands(fields,None,2.7)-budget
        limits.append(low)
    print('inner barriers uniform lower',min(limits),'all',limits,flush=True)
    assert min(limits)>0
    ang=np.array([v.midpoint(z,arb('1.3e-16')) for z in roots])
    pts=np.array([v.midpoint(arb('2.7')*u,arb('2e-15')) for u in roots])
    in0=phases(pts)
    outgoing=in0-trial_values(trial,c,pts)
    modes=np.arange(-320,321)
    native=np.array([v.radix_transform(vals,ang,-1)[modes%v.N]/v.N for vals in outgoing.T])
    # All coefficient norms at anchor are bounded independently.
    assert max(np.sum(abs(native),axis=1))<6
    v.ctx.prec=1024
    anchor=v.hankel_sequence(16*arb('2.7'),320)
    worst=1; where=None; lim=1
    count=550
    for first in range(0,count,10):
        js=range(first,min(count,first+10)); rr=np.array([3.03 if j==2 and not ORIGINAL else (54+3*j)/20 for j in js])
        terms=np.zeros((len(rr),ORDER+1,v.N),complex)
        for p,j in enumerate(js):
            exact_radius=arb('3.03') if j==2 and not ORIGINAL else arb(54+3*j)/20
            h=v.hankel_sequence(16*exact_radius,320)
            ratio=np.array([v.midpoint(a/b,arb('1e-15')) for a,b in zip(h,anchor)])
            for i in range(ORDER+1):
                terms[p,i,modes%v.N]=native[i]*ratio[abs(modes)]
            if j==count-1: lim=np.sum(abs(terms[p]),axis=1)@w
        sc=v.radix_transform(terms,ang,1).swapaxes(-2,-1)
        f=phases(rr[:,None]*ang)-sc
        rlow=continuous(f,np.minimum(.06,8/(16*rr)),26000,9e-8,sc,plane_remainder(rr))-budget
        for p in np.flatnonzero(rlow<0):
            rlow[p]=subbands(f[p],sc[p],rr[p])-budget
        if min(rlow)<worst: worst=min(rlow); where=rr[np.argmin(rlow)]
    conn=connector(trial,c,budget)
    print('circular lower',worst,'at radius',where,'connector lower',conn,
          'exterior scattered upper',lim+9e-8+budget,flush=True)
    assert worst>0 and conn>0 and lim+9e-8+budget<1


def connector(trial,c,budget):
    v.ctx.prec=320
    direct=v.wall((v.ii*2*v.pi*17/64).exp()); rwall=abs(direct); direct/=rwall
    rfirst=(9*rwall+arb('2.7'))/10; step=arb(1)/256
    last=arb('85.05')
    num=int(float((last-rfirst)/step))+2
    pts=np.array([v.midpoint((rfirst+j*step)*direct,arb('2e-14')) for j in range(-4,num+5)])
    dat=trial_values(trial,c,pts,connector=True)
    nband=32; half=BETA/nband; weight=half**np.arange(ORDER+1)
    conn=np.inf
    for band in range(nband):
        data=shifted(dat,(2*band+1-nband)*half)
        a,b=data[4:-5],data[5:-4]; a0,b0=a[:,0],b[:,0]
        unit=np.conj((a0+b0)/np.maximum(abs(a0+b0),1e-30))
        bound=np.minimum(np.real(a0*unit),np.real(b0*unit))
        for j in range(1,ORDER+1):
            bound-=weight[j]*np.maximum(abs(np.real(a[:,j]*unit)),abs(np.real(b[:,j]*unit)))
        dd=abs(np.diff(data,2,axis=0))@weight
        bound-=1.856*np.maximum.reduce([dd[j:j+len(bound)] for j in range(8)])
        conn=min(conn,min(bound))
    return conn-3600*350*(float(step)/.06)**10-10*.00019-budget-plane_remainder(float(last)+.025)-1e-10


def crossing():
    # A zero of the exact physical column on the r=3 ring, at some rotated
    # incidence. Certified opposite faces for two independent real projections.
    trial=v.Trial(); rows=coefficient_rows(trial)
    rows=[[v.from_dyadic(y) for y in cs] for cs in rows]
    src=[v.from_dyadic(y) for y in trial.src]
    theta0=arb('.0559815'); dtheta=arb('.00035')
    alpha0=arb('-.001137419'); dalpha=arb('.00015')
    xdir=acb(arb('.9117'),arb('.4108')); ydir=acb(arb('.8833'),arb('.4688'))
    assert abs(xdir)<1.001 and abs(ydir)<1.001 and (xdir.conjugate()*ydir).imag>arb('.05')
    count=256; zlist=[]; scatter=[]
    for j in range(count+1):
        z=3*(v.ii*(theta0+dtheta*(2*arb(j)/count-1))).exp()
        h=[]
        for y in src:
            t=16*abs(z-y); h.append(acb(-t.bessel_y(0),t.bessel_j(0))/4)
        zlist.append(z)
        scatter.append([sum(a*b for a,b in zip(cs,h)) for cs in rows])
    def value(i,alpha):
        z=zlist[i]; b=100*alpha
        return (16*v.ii*(z.real*alpha.cos()+z.imag*alpha.sin())).exp()-sum(c*b**j for j,c in enumerate(scatter[i]))
    low=[arb(1)]*4
    for j in range(count+1):
        alpha=alpha0+dalpha*(2*arb(j)/count-1)
        tests=[-(xdir.conjugate()*value(0,alpha)).real,(xdir.conjugate()*value(count,alpha)).real,
               -(ydir.conjugate()*value(j,alpha0-dalpha)).real,(ydir.conjugate()*value(j,alpha0+dalpha)).real]
        low=[min(a.lower(),b.lower()) for a,b in zip(low,tests)]
    # The boundary RMS of every Taylor column is <8.71e-11, from running
    # the main independent check. Use its analytic angular tail at this box.
    extent=abs(alpha0)+dalpha; rhow=arb('.15'); beta=100*extent
    residual=arb('8.71e-11')/(1-beta)+(16*arb('2.525')*rhow.sinh()).exp()*(extent/rhow)**6/(1-extent/rhow)
    physical=1340*residual
    assert physical<arb('3.8e-7')
    # theta-variable Cauchy bound on strip 0.03 gives |f''|<=2*150/.03^2.
    # Along the real alpha-variable the differentiated explicit polynomial
    # and incident plane give |f''|<20000.
    terr=2*150/arb('.03')**2*(2*dtheta/count)**2/8
    aerr=20000*(2*dalpha/count)**2/8
    proved=[q-arb('1.001')*(physical+(aerr if j<2 else terr)) for j,q in enumerate(low)]
    print('exact physical face lower bounds',proved,'correction',physical,flush=True)
    assert all(q>0 for q in proved)


if __name__=='__main__':
    if '--crossing' in sys.argv: crossing()
    elif '--connector' in sys.argv:
        t=v.Trial()
        print(connector(t,coefficient_rows(t),2.05e-7),flush=True)
    else: run()
