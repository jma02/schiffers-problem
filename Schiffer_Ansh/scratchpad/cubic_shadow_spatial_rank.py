"""Certify that possible physical zeros in a shadow band have positive spatial index."""

import argparse
import math
import os
from pathlib import Path
import runpy

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

previous = runpy.run_path(str(Path(__file__).with_name("cubic_shadow_bernstein.py")))
shadow = previous["shadow"]
arb = shadow.arb


def derivative_constants(offset):
    grid = list(range(offset,offset+4))
    leb = arb(0)
    peano = arb(0)
    for m in range(256):
        s = arb(2*m+1,1)/512
        weights = []
        for i in grid:
            value = sum(math.prod(s-j for j in grid if j!=i and j!=omit)
                        for omit in grid if omit!=i)/math.prod(i-j for j in grid if j!=i)
            weights.append(abs(value))
        leb=leb.max(sum(weights))
        peano=peano.max(sum(w*abs(i-s)**4/24 for i,w in zip(grid,weights)))
    return float(leb.upper())+1e-9,float(peano.upper())+1e-9


def run(a,b,start,end,nalpha,tol):
    coeff=previous["coefficient_bank"]()
    shadow.v.ctx.prec=448
    anchor=shadow.v.hankel_sequence(16*arb("2.7"),100)
    R=arb(str(a)); tmin=R/arb(str(b))
    D=shadow.fourth_bounds(R,tmin,coeff,anchor)
    nps=max(24,math.ceil(4.2*(D[0]/(24*tol))**.25))
    nts=max(12,math.ceil(float(1-tmin)*(D[2]/(24*tol))**.25))
    hp,ha,ht=4.2/nps,2*np.pi/nalpha,float(1-tmin)/nts
    constants={i:derivative_constants(i) for i in (-2,-1,0)}
    print("rank grid",nps,nalpha,nts,"derivative constants",constants,flush=True)
    alpha=shadow.reducer(coeff,nalpha)
    pp=[-shadow.WIDTH+2*shadow.WIDTH*j/nps for j in range(nps+1)]
    d2=np.zeros(3); layers=[]; all_margin=np.inf; count=0; fallback=0; smallest_j=np.inf; negative=0
    model_error=0.00000089
    # True-minus-truncated raw field is a Helmholtz solution, bounded by model_error
    # also on each radius-1/k circle about the target boxes (all r>2.7 there).
    gradient_error=float(2*16/(shadow.v.pi*arb(1).bessel_j(1))) * model_error
    factor=(1-(2.1/a)**2)**-.5+1e-9
    physical_p=factor*(gradient_error+16*(2.1/a)*model_error)
    physical_t=(b*b/a)*factor*(gradient_error+16*model_error)
    # Uniform double rounding upper per Bernstein coefficient (three transforms of norm <5).
    control_error=2e-8

    def inspect(poly,op,ot):
        nonlocal count,fallback,smallest_j,negative
        ep=D[0]*hp**4*(9/384 if op==-1 else 1/24)+1e-10
        ea=D[1]*ha**4*9/384+1e-10
        et=D[2]*ht**4*(9/384 if ot==-1 else 1/24)+1e-10
        lp=1.25 if op==-1 else 2
        val_error=ep+lp*ea+lp*1.25*et+model_error+control_error
        field=previous["best_projection"](poly,per_box=True)-val_error
        needs=field<=0
        if not np.any(needs):
            return float(np.min(field))
        count+=int(np.sum(needs))
        q=poly[needs]
        qp=(3*np.diff(q,axis=2)/hp).reshape(len(q),-1)
        qt=(3*np.diff(q,axis=1)/ht).reshape(len(q),-1)
        assert max(np.max(abs(qp)),np.max(abs(qt)))<100
        ldp,cdp=constants[op]; ldt,cdt=constants[ot]
        # Multiplication by a derivative Lagrange operator costs L'_x/h_x.
        errp=cdp*D[0]*hp**3+ldp/hp*(ea+1.25*et)+physical_p+6*control_error/hp+1e-8
        errt=cdt*D[2]*ht**3+ldt/ht*(ea+1.25*ep)+physical_t+6*control_error/ht+1e-8
        # At the relevant spatial orientation, det(F_p,F_t)>0 means positive physical degree:
        # det(d(x,y)/d(p,t))=rR/(sqrt(r²-p²)t²)>0. The gauge derivative of
        # U/I contributes a multiple of U, vanishing at a candidate zero.
        jac=np.imag(qp.conjugate()[:,:,None]*qt[:,None,:])
        debit=errp*np.max(abs(qt),axis=1)+errt*np.max(abs(qp),axis=1)+errp*errt+1e-10
        positive=jac.min(axis=(1,2))-debit
        neg=-jac.max(axis=(1,2))-debit
        guaranteed=np.maximum(positive,neg)
        negative+=int(np.sum(neg>0))
        smallest_j=min(smallest_j,float(np.min(guaranteed)))
        fallback+=int(np.sum(guaranteed<=0))
        field[needs]=guaranteed
        return float(np.min(field))

    loss=sum(D*np.array([hp,ha,ht])**4*np.array([1/24,9/384,1/24])*[1,2,2.5]+1e-10)
    for j in range(nts+1):
        t=tmin+(1-tmin)*j/nts
        u=shadow.slice_field(R,t,alpha,anchor,pp)
        d2[0]=max(d2[0],np.max(abs(u[:-2]+u[2:]-2*u[1:-1])))
        d2[1]=max(d2[1],np.max(abs(np.roll(u,1,axis=1)+np.roll(u,-1,axis=1)-2*u)))
        if len(layers)>=2: d2[2]=max(d2[2],np.max(abs(u+layers[-2]-2*layers[-1])))
        layers.append(u)
        if len(layers)>4: layers.pop(0)
        if len(layers)==4:
            for target,offset in [(j-2,-1)]+([(0,0)] if j==3 else [])+([(j-1,-2)] if j==nts else []):
                t0=tmin+(1-tmin)*target/nts
                t1=tmin+(1-tmin)*(target+1)/nts
                if R/t0<arb(str(start)) or R/t1>arb(str(end)): continue
                val=previous["bezier_cells"](layers,offset,inspector=inspect)
                all_margin=min(all_margin,val)
                if val<=0: print("unresolved radius cell",float(R/t1),float(R/t0),val,flush=True)
    surplus=np.dot(d2,np.array([.30,.125,.30])*[1,2,2.5])
    print("ordinary chord reserve",.0008-loss-surplus-1.1e-6,
          "Bernstein/rank native min",all_margin,"rank-tested",count,
          "absolute Jacobian reserve",smallest_j,"negative",negative,"unresolved",fallback,flush=True)
    assert .0008-loss-surplus-1.1e-6>0 and all_margin>0


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--target",type=float,nargs=2,default=[6.5,6.621])
    parser.add_argument("--padding",type=float,nargs=2,default=[6.477,6.646])
    parser.add_argument("--angles",type=int,default=4096)
    parser.add_argument("--tol",type=float,default=.000001)
    args=parser.parse_args()
    assert args.angles>=512 and args.angles&(args.angles-1)==0
    assert args.padding[0]<=args.target[0]<args.target[1]<=args.padding[1]
    run(*args.padding,*args.target,args.angles,args.tol)
