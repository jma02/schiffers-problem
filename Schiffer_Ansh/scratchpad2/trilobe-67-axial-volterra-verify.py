"""Certify axial exterior fits, unfolded Volterra residual and nonzero interior jets."""
import argparse
import json
import math
import runpy
from pathlib import Path

base=Path(__file__).resolve().parent
D=runpy.run_path(str(base/"trilobe-all-incidences-conormal.py"),init_globals={"LOW_FREQUENCY":True})
arb,acb,pi,k,N,M,C,sc,H=[D[x] for x in ("arb","acb","pi","k","N","M","C","scale","hankel")]
from flint import acb_poly,arb_poly,ctx
ctx.prec=210
b=arb(3)/50
wc=(4*b/(1+(1+32*b*b).sqrt())).root(3)
f=lambda w:w+b*w**4+b/w**2
fp=lambda w:1+4*b*w**3-2*b/w**3
a=f(arb(1)); xmax=f(1/wc);dx=xmax-a;dw=1-wc
data=json.loads((base/"trilobe-67-axial-pair.json").read_text())


def poly(c):
    x=acb_poly([0,1]);t0=acb_poly([1]);t1=x;out=c[0]*t0+c[1]*t1
    for v in c[2:]:
        t0,t1=t1,2*x*t1-t0
        out+=v*t1
    return out


def wt(n):
    theta=[(pi*j/n).cos() for j in range(2*n)]
    weights=[]
    for j in range(n+1):
        z=arb(1)
        for m in range(2,n+1,2):
            z+=arb(2 if m<n else 1)/(1-m*m)*theta[j*m%(2*n)]
        weights.append(z*(1 if j in (0,n) else 2)/n)
    assert min(weights)>0
    return [(1+theta[i])/2 for i in range(n+1)], [v/2 for v in weights]


def tail(B,degree,power,sigma):
    return 2*B*(degree+1)**power*(-sigma*(degree+1)).exp()/(1-(-sigma).exp()*(arb(degree+2)/(degree+1))**power)


def run(sign,nt=600,degree=375,ng=148):
    cc=[sum(C["cos"][n][m]*sign**m for m in range(M+1))*sc[n] for n in range(N+1)]
    P,Q=([acb(float.fromhex(x),float.fromhex(y)) for x,y in data[str(sign)][v]] for v in ("p","q"))
    ppol,qpol=poly(P),poly(Q)
    p=lambda x:(x-a)*ppol(2*(x-a)/dx-1)
    q=lambda w:(1-w)*qpol(2*(w-wc)/dw-1)
    # Bounds throughout the Bernstein ellipse of parameter 1 in normalized w,
    # with the integration variable on its real interval.
    eta=arb(1);ch=eta.cosh()
    wmin=(1+wc)/2-dw/2*ch;wmax=(1+wc)/2+dw/2*ch
    A=wmax+b*wmax**4+b/wmin**2
    B=1/wmin+b/wmin**4+b*wmax**2
    ymax=max(A,B,a); span=B+A
    kern=k*k*span/4*(k*((B+ymax)*(ymax+A)).sqrt()).exp()
    Wnorm=(2*wmax+1+wc)/dw;Xnorm=(2*ymax+xmax+a)/dx
    qmax=(1+wmax)*sum(abs(z)*(2*Wnorm+1)**i for i,z in enumerate(Q))
    pmax=(ymax+a)*sum(abs(z)*(2*Xnorm+1)**i for i,z in enumerate(P))
    jp=1+4*b*wmax**3+2*b/wmin**3
    Rstrip=qmax+pmax+(1+wmax)*kern*qmax*jp+(B+a)*kern*pmax
    rtail=tail(Rstrip,degree,0,eta);rdtail=tail(Rstrip,degree,2,eta)*2/dw
    assert rtail<arb(1)/10**17 and rdtail<arb(1)/10**10
    # In the Bernstein ellipse of the normalized integration parameter at *real*
    # w, normalized v and y are convex combinations of the parameter ellipse
    # with endpoints ±1. Their Chebyshev factors cost exp(i).
    ymax_2=a+dx*(1+ch)/2
    yy=max(A,ymax_2)
    kk=k*k*(xmax-wc)/4*(k*((xmax+yy)*(a+yy)).sqrt()).exp()
    qpmax=(1+wmax)*sum(abs(z)*(eta*i).exp() for i,z in enumerate(Q))
    ppmax=(ymax_2+a)*sum(abs(z)*(eta*i).exp() for i,z in enumerate(P))
    ierr=2*tail(kk*(jp*dw*qpmax+dx*ppmax),ng,0,eta)
    assert ierr<arb(1)/10**17
    # R(w) is tested at a full trigonometric grid of 2 nt nodes. Its values
    # use a normalized Clenshaw-Curtis quadrature, exact on degree ng.
    nodes,weights=wt(ng)
    Ipoly=arb_poly([arb(1)/(math.factorial(i)*math.factorial(i+1)) for i in range(40)])
    maxz=(k*dx/2+k*(a-wc)/2)**2/4
    itail=maxz**40/(math.factorial(40)*math.factorial(41))/(1-maxz/(41*42))
    # On the actual real interval all factors lie between min f and xmax:
    # k²(beta-alpha)²/16 bounds z. Real Chebyshev value bounded by its l1 norm.
    trunc=itail*k*k*(xmax-wc)/4*(dx**2*sum(map(abs,P))+dw**2*jp*sum(map(abs,Q)))
    assert trunc<arb(1)/10**17
    def kval(x,A,B):return k*k*(B-A)/4*Ipoly(k*k/4*(x-A)*(B-x))
    worst=arb(0);ep=arb(0)
    for j in range(nt+1):
        u=(1+(pi*j/nt).cos())/2
        w=wc+dw*u;aa,bb=f(w),f(1/w)
        rin=sum(W*kval(f(v),aa,bb)*q(v)*fp(v) for s,W in zip(nodes,weights) for v in [w+(1-w)*s])*(1-w)
        rout=sum(W*kval(y,aa,bb)*p(y) for s,W in zip(nodes,weights) for y in [a+(bb-a)*s])*(bb-a)
        worst=max(worst,abs(q(w)+p(bb)+rin+rout))
        x=a+dx*u
        yy=H(k*x,N)
        physical=acb(0,sign*k*x).exp()+sum(v*c for v,c in zip(yy,cc))
        ep=max(ep,abs(p(x)-physical))
    # Reproduce the residual on all real w and differentiate w.r.t. w by
    # the algebraic Markov bound ||P'|| <= degree² ||P|| on [-1,1].
    assert 2*nt>3*degree
    res=3*(worst+ierr+trunc+rtail)+rtail
    resp=3*degree**2*2/dw*(worst+ierr+trunc+rtail)+rdtail
    # Independent ellipse for the native outgoing trial restricted to the axis.
    sig=arb(7)/10
    exmin=(xmax+a)/2-dx/2*sig.cosh(); ez=k*dx/2*sig.sinh()
    bh=[2*ez.exp()+2/(pi*k*exmin)]*2
    for i in range(1,N):bh.append(2*i/(k*exmin)*bh[-1]+bh[-2])
    emax=ez.exp()+sum(abs(c)*bb for c,bb in zip(cc,bh))+dx*(1+sig.cosh())*sum(abs(c)*(sig*i).exp() for i,c in enumerate(P))
    edeg=146
    et=tail(emax,edeg,0,sig);edt=tail(emax,edeg,2,sig)*2/dx
    assert 2*nt>3*edeg
    ex=3*(ep+et)+et; exp=3*edeg**2*2/dx*(ep+et)+edt
    print("incident",sign,"grid nodal residual",float(worst.upper()),"fit exterior nodal",float(ep.upper()),flush=True)
    print("Volterra uniform residual and w derivative",float(res.upper()),float(resp.upper()),flush=True)
    print("exterior-fit uniform error and axial derivative",float(ex.upper()),float(exp.upper()),flush=True)
    assert res<arb(1)/10**7 and resp<arb(1)/100
    assert ex<arb(4)/10**9 and exp<arb(5)/10**7
    xx=acb_poly([0,1])
    dq=-(qpol)+(1-xx)*qpol.derivative()
    # q=(dw/2)(1-x)Qpol(x), so q'_w= -Qpol+(1-x)Qpol'.
    # Direct interval subdivision avoids differentiating under a near-zero
    # quotient at the focal end or the true rim.
    low=arb(1000000);lowp=arb(1000000)
    grid=100000 if sign==-1 else 750000
    for j in range(grid+1):
        x=2*arb(j)/grid-1
        low=min(low,abs(qpol(x)));lowp=min(lowp,abs(dq(x)))
    diff=sum(i*i*abs(c) for i,c in enumerate(Q))
    # For the derivative in x, dq'=-2Q'+(1-x)Q''.
    differ=2*diff+2*sum(i**4*abs(c) for i,c in enumerate(Q))
    low-=diff/grid; lowp-=differ/grid
    print("min |q/(1-w)|, |dq/dw|",float(low.lower()),float(lowp.lower()),flush=True)
    assert min(low,lowp)>arb(1)/10


if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--sign",type=int,choices=(-1,1),default=-1)
    run(ap.parse_args().sign)
