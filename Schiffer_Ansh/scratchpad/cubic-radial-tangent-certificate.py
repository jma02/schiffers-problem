"""Certify the physical radial-tangency test on a front-strip radial band.

Grid variables are physical radius, relative polar angle, and incident angle.
The radial derivative is at fixed polar angle (not fixed transverse offset).
"""
import argparse
import importlib.util
import math
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np


HERE=Path(__file__).resolve().parent
SCRATCH=next(p for p in (HERE,*HERE.parents) if (p/"gaussian-beam-nested-ovals.py").is_file())
name="cubic-corotating-sectors-certificate.py"
path=next(p for p in (HERE/name,SCRATCH/name,HERE.parent/"shell"/name) if p.is_file())
spec=importlib.util.spec_from_file_location("sectors",path)
co=importlib.util.module_from_spec(spec)
spec.loader.exec_module(co)
v=co.v
arb=v.arb
K=16
DEG=12
N=DEG+1


def lobatto():
    roots=[(v.pi*j/DEG).cos() for j in range(N)]
    mat=[]
    for i in range(N):
        row=[]
        for j in range(N):
            weight=arb(2)/DEG/(2 if i in (0,DEG) else 1)/(2 if j in (0,DEG) else 1)
            row.append(v.midpoint(weight*(v.pi*i*j/DEG).cos(),arb("1.3e-16")).real)
        mat.append(row)
    return roots,np.array(mat)


def grid(lo,hi,count,roots):
    return [[lo+(hi-lo)*(arb(j)+(1-x)/2)/count for x in roots] for j in range(count)]


def restriction(side):
    """Exact dyadic Chebyshev coefficients of T_j((x+side)/2)."""
    a=np.zeros((N,N),float)
    a[0,0]=1
    a[1,1]=.5
    a[0,1]=side*.5
    for j in range(1,DEG):
        # T_{j+1}((x+side)/2) = (x+side) T_j((x+side)/2) - T_{j-1}((x+side)/2).
        col=a[:,j]
        mul=np.zeros(N,float)
        mul[1]+=col[0]
        mul[:-1]+=.5*col[1:]
        mul[2:]+=.5*col[1:-1]
        a[:,j+1]=mul+side*col-a[:,j-1]
    return a


def derivative_bounds(coeff,anchor,Rmax):
    order=N
    mass=[sum(abs(v.from_dyadic(z)) for z in row) for row in coeff]
    absrows=[[abs(v.from_dyadic(z)) for z in row] for row in coeff]
    hk=v.hankel_sequence(arb("43.2"),100+order+1)
    leg=[arb(1)]
    for j in range(order):
        leg.append(K*Rmax*sum(math.comb(j,s)*leg[j-s] for s in range(j+1)))
    # [U e^-ikr, (D_r U-ik cos(phi)U)e^-ikr / 2].
    totals=[[arb((2*K)**order),leg[order],arb(0)],[arb(0),arb(0),arb(0)]]
    for m,row,ab in zip(co.SPATIAL,absrows,mass):
        n=abs(int(m)); ref=abs(anchor[n])
        d=[]
        for j in range(order+2):
            d.append(arb(K/2)**j*sum(math.comb(j,s)*abs(hk[abs(n+j-2*s)]) for s in range(j+1))/ref)
        demod=sum(math.comb(order,s)*K**(order-s)*d[s] for s in range(order+1))
        demod1=sum(math.comb(order,s)*K**(order-s)*d[s+1] for s in range(order+1))
        alpha=sum(g*abs(int(m)-int(l))**order for g,l in zip(row,co.INC))
        totals[0][0]+=ab*demod
        totals[1][0]+=ab*(demod1+K*demod)/2
        totals[0][1]+=ab*n**order
        totals[1][1]+=ab*(d[1]*n**order+K*(abs(n+1)**order+abs(n-1)**order)/2)/2
        totals[0][2]+=alpha
        totals[1][2]+=alpha*(d[1]+K)/2
    return [[q.upper() for q in row] for row in totals]


def choose_grid(lo,hi,span,totals,tol):
    widths=[hi-lo,2*span,2*v.pi]
    div=2**(DEG-1)*math.factorial(N)
    counts=[]
    for j,width in enumerate(widths):
        d=max(float(totals[0][j]),float(totals[1][j]))
        count=max(1,math.ceil(float(width)/2*(d/(div*tol))**(1/N)))
        counts.append(count)
    maxerror=0.
    for row in totals:
        losses=[row[j]*(widths[j]/(2*counts[j]))**N/div for j in range(3)]
        # DCT orthogonality and Cauchy-Schwarz bound the Lobatto Lebesgue
        # constant by sqrt(2*(DEG+1)) < 6.
        losses=sorted(losses,key=float,reverse=True)
        bound=sum(e*6**j for j,e in enumerate(losses))
        maxerror=max(maxerror,float(bound.upper()))
    return counts,maxerror+1e-15


def angular_tables(coeff,ar,br):
    angles=np.array([float(a) for a in ar])
    beta=np.array([float(b) for b in br])
    base=v.unit_exp(-co.INC[:,None]*angles[None,:])
    az=(coeff@base)*v.unit_exp(co.SPATIAL[:,None]*angles[None,:])
    ang=v.unit_exp(beta[:,None]*co.SPATIAL)
    cosbeta=np.array([v.midpoint(b.cos(),arb("1.3e-16")).real for b in br])
    return az,ang,cosbeta


def radial_slice(r,az,ang,cosbeta,anchor):
    h=v.hankel_sequence(K*r,101)
    phase=(-v.ii*K*r).exp()
    ratio=[]
    deriv=[]
    for n in range(101):
        ratio.append(v.midpoint(phase*h[n]/anchor[n],arb("1e-15")))
        deriv.append(v.midpoint(phase*(n*h[n]/r-K*h[n+1])/anchor[n],arb("3e-14")))
    ratio=np.array(ratio)[abs(co.SPATIAL)]
    deriv=np.array(deriv)[abs(co.SPATIAL)]
    s=(ang*ratio)@az
    sr=(ang*deriv)@az
    plane=v.unit_exp(K*float(r)*(cosbeta-1))
    return np.stack((plane[:,None]-s,.5*(-sr+1j*K*cosbeta[:,None]*s)),axis=-1)


def transform(c,mat,axis):
    z=np.moveaxis(c,axis,0)
    return np.moveaxis((mat@z.reshape(N,-1)).reshape(z.shape),0,axis)


def lower(c):
    flat=c.reshape(-1,2)
    base=flat[0]
    best=0.
    for j in (0,1):
        if abs(base[j])>0:
            phase=base[j].conjugate()/abs(base[j])
            low=abs(base[j])-np.sum(abs((flat[1:,j]*phase).real))
            best=max(best,low)
    if best>0.00012: return best
    # Additional real supporting planes of the four-vector. Any chosen real
    # unit is admissible; only the final dot products enter the lower bound.
    f=np.empty((len(flat),4))
    f[:,0:2],f[:,2:]=flat.real,flat.imag
    cols=np.array([f[N*N],f[N],f[1]]).T
    residual=f[0]-cols@np.linalg.lstsq(cols,f[0],rcond=1e-11)[0]
    size=np.linalg.norm(residual)
    if size>1e-15:
        unit=residual/size
        best=max(best,(f[0]@unit)-np.sum(abs(f[1:]@unit)))
    return best


def certify_box(c,threshold,restr,depth=0):
    assert np.sum(abs(c))<2000
    bound=lower(c)-5e-9
    if bound>threshold: return bound,1,depth
    if depth>=28: return bound,1,depth
    # Split the coordinate carrying the largest still unresolved variation.
    weights=[np.sum(abs(np.take(c,range(1,N),axis=i))) for i in range(3)]
    axis=int(np.argmax(weights))
    left=certify_box(transform(c,restr[0],axis),threshold,restr,depth+1)
    if left[0]<=threshold:return left
    right=certify_box(transform(c,restr[1],axis),threshold,restr,depth+1)
    return min(left[0],right[0]),left[1]+right[1],max(left[2],right[2])


def run(start,end,tol,physical,checkpoint):
    lo,hi=arb(start),arb(end)
    span=(arb("2.1")/lo).asin()+arb("1e-10")
    v.ctx.prec=448
    coeff=co.extract()
    assert sum(abs(v.from_dyadic(z)) for z in coeff.flat)<60
    anchor=v.hankel_sequence(arb("43.2"),100)
    totals=derivative_bounds(coeff,anchor,hi)
    counts,interpolation=choose_grid(lo,hi,span,totals,tol)
    nr,nb,na=counts
    # A two-component complex Euclidean norm dominates each separate modulus.
    threshold=physical+1.415*interpolation+1.5e-6
    print("band",start,end,"blocks",counts,"per-component interpolation",interpolation,
          "combined threshold",threshold,flush=True)
    roots,mat=lobatto()
    rr=grid(lo,hi,nr,roots)
    bb=grid(-span,span,nb,roots)
    aa=grid(arb(0),2*v.pi,na,roots)
    ar=[a for row in aa for a in row]
    br=[b for row in bb for b in row]
    az,ang,cosbeta=angular_tables(coeff,ar,br)
    restr=(restriction(-1),restriction(1))
    best=100.;total=0;maximum_depth=0
    failed=[]
    for ir,row in enumerate(rr):
        if checkpoint is not None and ir!=checkpoint: continue
        nodes=np.array([radial_slice(r,az,ang,cosbeta,anchor) for r in row])
        assert np.max(abs(nodes))<100
        nodes=transform(nodes,mat,0)
        for ib in range(nb):
            if float(lo)*min(abs(float(bb[ib][0].sin())),abs(float(bb[ib][-1].sin())))>2.1000001 and float(bb[ib][0])*float(bb[ib][-1])>0: continue
            plane=transform(nodes[:,ib*N:(ib+1)*N],mat,1)
            for ia in range(na):
                c=transform(plane[:,:,ia*N:(ia+1)*N],mat,2)
                ans,leaves,depth=certify_box(c,threshold+1e-5,restr)
                best=min(best,ans)
                maximum_depth=max(maximum_depth,depth)
                total+=leaves
                if ans<=threshold:
                    failed.append((ir,ib,ia,ans))
        if ir in (0,nr-1) or (ir+1)%5==0:
            print("radial blocks through",ir,"lower",best,"leaves",total,"max depth",maximum_depth,"failed",failed[:5],flush=True)
    print("FINAL",start,end,"model lower",best,"physical lower",best-threshold,
          "leaves",total,"depth",maximum_depth,"unresolved",len(failed),failed[:10],flush=True)
    return best>threshold


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--band",nargs=2,default=["2.7","6.65"])
    parser.add_argument("--tol",type=float,default=8e-8)
    parser.add_argument("--physical",type=float,default=0.00009)
    parser.add_argument("--one-radial-block",type=int)
    args=parser.parse_args()
    passed=run(*args.band,args.tol,args.physical,args.one_radial_block)
    if not passed: raise SystemExit(1)
