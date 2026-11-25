"""Uniform physical lower bound in the forward shadow of the k=16 asymmetric oval.

The tensor coordinates are transverse displacement p, incident azimuth alpha,
and inverse radius t=R/r on each band. Each alpha uses only its own native wave.
Requires NumPy, python-flint, and the previously certified frozen angular bank.
"""
import importlib.util
import math
import os
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

HERE=Path(__file__).resolve().parent
name="cubic-corotating-sectors-certificate.py"
path=next(p for p in (HERE/name,HERE/".worktrees/shell"/name) if p.is_file())
spec=importlib.util.spec_from_file_location("corotating",path)
co=importlib.util.module_from_spec(spec)
spec.loader.exec_module(co)
v=co.v
arb=v.arb
K=16
WIDTH=arb("2.1")


def fourth_bounds(R,tmin,coeff,anchor):
    """Bound the fourth derivative separately in p, alpha and t."""
    from flint import arb_series,ctx
    ctx.cap=5
    var=arb_series([0,1],5)
    directions=[]
    for P,T in [(WIDTH+var,arb_series([1],5)),(arb_series([WIDTH],5),1+var)]:
        x=P*T/R
        # Both asin(p*t/R) and K*p^2*t/[R(1+sqrt(1-x^2))]
        # have nonnegative power coefficients for positive p,t. Absolute
        # pure derivatives on the rectangle are largest at (WIDTH,1).
        phi=x.asin(); lam=K*P*P*T/(R*(1+(1-x*x).sqrt()))
        directions.append(([phi[j] for j in range(5)],[lam[j] for j in range(5)]))
    totals=[arb(0),arb(0),arb(0)]
    for n,row in zip(co.SPATIAL,coeff):
        n=int(n); u=abs(n)
        raw=[abs(v.from_dyadic(x)) for x in row]; mass=sum(raw)
        fac=(2/(v.pi*K*R)).sqrt()/abs(anchor[u])
        g=[fac*co.gamma_moment(u,j,1/(K*R))/math.factorial(j) for j in range(5)]
        root=[arb(1)]+[abs(math.prod(arb(1)/2-i for i in range(j)))*
                        tmin**(arb(1)/2-j)/math.factorial(j) for j in range(1,5)]
        amp=[sum(root[j-l]*g[l] for l in range(j+1)) for j in range(5)]
        for ix,(pa,la) in zip((0,2),directions):
            phase=[u*pa[l]+la[l] for l in range(5)]
            osc=[arb(1)]
            for j in range(1,5):
                osc.append(sum(l*phase[l]*osc[j-l] for l in range(1,j+1))/j)
            term=g[0]*osc[4] if ix==0 else sum(amp[l]*osc[4-l] for l in range(5))
            totals[ix]+=24*mass*term
        totals[1]+=g[0]*sum(w*(n-int(l))**4 for w,l in zip(raw,co.INC))
    return np.array([float(x.upper())+1e-8 for x in totals])


def reducer(coeff,nalpha):
    nodes=np.array([v.midpoint(z,arb("1.3e-16")) for z in v.angular_nodes(nalpha)])
    terms=np.zeros((len(co.SPATIAL),nalpha),complex)
    terms[np.arange(len(co.SPATIAL))[:,None],(co.SPATIAL[:,None]-co.INC[None,:])%nalpha]=coeff
    return v.radix_transform(terms,nodes,1)


def slice_field(R,t,alpha_transform,anchor,pvalues):
    r=R/t
    hr=v.hankel_sequence(K*r,100)
    carrier=(-v.ii*K*r).exp()
    HR=np.array([v.midpoint(carrier*h/a,arb("2e-15")) for h,a in zip(hr,anchor)])
    # Subtractive cancellation in the longitudinal phase is avoided.
    phi=[];phase=[]
    for p in pvalues:
        s=p/r
        phi.append(float(s.asin()))
        phase.append(float(K*(p*p/r)/(1+(1-s*s).sqrt())))
    matrix=v.unit_exp(np.asarray(phi)[:,None]*co.SPATIAL[None,:]+np.asarray(phase)[:,None])
    matrix*=HR[abs(co.SPATIAL)]
    # Explicit einsum sums 201 complex products. Roundoff allowance below
    # far exceeds the standard summation bound at the verified coefficient mass.
    return 1-matrix@alpha_transform


def cells(previous,current):
    # Eight vertex projections on the mean phase of each tensor box enclose
    # the trilinear interpolant by convexity. Axial-angle grid is periodic.
    nodes=[]
    for layer in (previous,current):
        for col in (layer[:-1],layer[1:]):
            nodes.extend((col,np.roll(col,-1,axis=-1)))
    avg=sum(nodes)
    rot=np.conj(avg)/np.maximum(abs(avg),1e-100)
    return min(np.min(np.real(x*rot)) for x in nodes)


def check(Rnum,Rmax,coeff,anchor,nalpha=1024,tol=.005):
    R=arb(str(Rnum));tmin=R/arb(str(Rmax))
    D=fourth_bounds(R,tmin,coeff,anchor)
    nps=max(24,math.ceil(4.2*(D[0]/(24*tol))**.25))
    nts=max(12,math.ceil(float(1-tmin)*(D[2]/(24*tol))**.25))
    grid=np.array([4.2/nps,2*np.pi/nalpha,float(1-tmin)/nts])
    # Tensor order: p,alpha,t. Uniform cubic Lebesgue bounds are 2,1.25,2.
    # Put the largest scalar interpolation error first to reduce loss.
    weights=np.array([1.,2.,2.5])
    losses=D*grid**4*np.array([1/24,9/384,1/24])*weights+1e-10
    print("band",Rnum,Rmax,"grid",nps,nalpha,nts,"fourth",D,"loss",losses,flush=True)
    alpha_transform=reducer(coeff,nalpha)
    pp=[-WIDTH+2*WIDTH*j/nps for j in range(nps+1)]
    prev=None
    lo=10.;pointmin=10.; d2=np.zeros(3);older=None
    for j in range(nts+1):
        t=tmin+(1-tmin)*j/nts
        cur=slice_field(R,t,alpha_transform,anchor,pp)
        pointmin=min(pointmin,np.min(abs(cur)))
        d2[0]=max(d2[0],np.max(abs(cur[:-2]+cur[2:]-2*cur[1:-1])))
        d2[1]=max(d2[1],np.max(abs(np.roll(cur,1,axis=1)+np.roll(cur,-1,axis=1)-2*cur)))
        if older is not None:d2[2]=max(d2[2],np.max(abs(cur+older-2*prev)))
        if prev is not None:lo=min(lo,cells(prev,cur))
        older,prev=prev,cur
    # The reference extraction controls all omitted angular modes, numerical
    # construction and the solution discrepancy by 4e-6 in physical units.
    surplus=np.dot(d2,np.array([.30,.125,.30])*weights)
    answer=lo-sum(losses)-surplus-4.2e-6
    print("band",Rnum,Rmax,"node",pointmin,"cell hull",lo,"chord surplus",surplus,"lower",answer,flush=True)
    return answer


def main():
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--tol",type=float,default=.00005)
    parser.add_argument("--angles",type=int,default=1024)
    parser.add_argument("--bands",type=float,nargs="+",default=[8,10,12,20,38,65])
    args=parser.parse_args()
    assert args.angles>=512 and args.angles&(args.angles-1)==0
    coeff=co.extract()
    assert np.sum(abs(coeff))<60
    v.ctx.prec=448
    anchor=v.hankel_sequence(K*arb("2.7"),100)
    results=[check(lo,hi,coeff,anchor,args.angles,args.tol) for lo,hi in zip(args.bands,args.bands[1:])]
    assert min(results)>0,results


if __name__=="__main__":main()
