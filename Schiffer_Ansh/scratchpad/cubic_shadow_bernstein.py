"""Use Bernstein coefficients of the local tensor cubic on weak shadow cells."""

import argparse
import contextlib
from fractions import Fraction as Q
import io
import math
import os
from pathlib import Path
import runpy

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


other = runpy.run_path(str(Path(__file__).with_name("cubic_shadow_convex_hull.py")))
shadow = other["shadow"]


def transfer(offset):
    nodes = list(range(offset, offset+4))
    rows = [[Q(x==0) for x in nodes],[],[],[Q(x==1) for x in nodes]]
    for endpoint, index, sign in ((0,1,1),(1,2,-1)):
        for x in nodes:
            derivative = sum(Q(math.prod(endpoint-j for j in nodes if j!=x and j!=omit),
                               math.prod(x-j for j in nodes if j!=x)) for omit in nodes if omit!=x)
            rows[index].append(Q(x==endpoint)+sign*derivative/3)
    assert max(sum(abs(c) for c in row) for row in rows) < 5
    return np.array(rows,dtype=float)


maps = {offset: transfer(offset) for offset in (-2,-1,0)}


def coefficient_bank():
    captured=io.StringIO()
    with contextlib.redirect_stdout(captured):
        coeff=shadow.co.extract()
    record=captured.getvalue().strip()
    print(record,flush=True)
    assert record.startswith("anchor omitted angular coefficient l1 ")
    assert float(record.split()[-1])<3.68e-7 and np.sum(abs(coeff))<60
    return coeff


def best_projection(bezier, per_box=False):
    pool = bezier.reshape(-1,64)
    corners = bezier[:,::3,::3,::3].reshape(-1,8)
    base = np.sum(corners,axis=1)
    best = np.full(len(base),-np.inf)
    def test(values):
        direction = np.conj(values)/np.maximum(abs(values),1e-100)
        projs = np.real(pool*direction[:,None])
        np.maximum(best,projs.min(axis=1),out=best)
        np.maximum(best,-projs.max(axis=1),out=best)
    test(base)
    for i in range(8):
        test(corners[:,i])
        for j in range(i):
            test(1j*(corners[:,i]-corners[:,j]))
    return best if per_box else float(best.min())


def bezier_cells(layers, offset_t, floor=.0008, inspector=None):
    nps = len(layers[0])-1
    nalpha = layers[0].shape[1]
    low = 10.
    for start in range(0,nps,64):
        stop = min(nps,start+64)
        corner = []
        for layer in layers[-offset_t:2-offset_t]:
            for p in (0,1):
                row = layer[start+p:stop+p]
                corner += [row,np.roll(row,-1,axis=1)]
        avg = sum(corner)
        direction = np.conj(avg)/np.maximum(abs(avg),1e-100)
        cheap = np.minimum.reduce([np.real(row*direction) for row in corner])
        ip, ia = np.nonzero(cheap<floor)
        ip += start
        offsets = np.maximum(-ip,np.minimum(-1,nps-3-ip))
        for op in (0,-1,-2):
            which = offsets==op
            if not np.any(which):
                continue
            iy = ip[which][:,None,None]+np.arange(op,op+4)[None,:,None]
            iax = (ia[which][:,None,None]+np.arange(-1,3)[None,None,:])%nalpha
            data = np.stack([layer[iy,iax] for layer in layers],axis=1)
            poly = np.einsum("it,btpa->bipa",maps[offset_t],data)
            poly = np.einsum("jp,bipa->bija",maps[op],poly)
            poly = np.einsum("ka,bija->bijk",maps[-1],poly)
            value = best_projection(poly) if inspector is None else inspector(poly,op,offset_t)
            low = min(low,value)
    return low


def check(a,b,coeff,anchor,nalpha,tol):
    arb = shadow.arb
    R=arb(str(a)); tmin=R/arb(str(b))
    D=shadow.fourth_bounds(R,tmin,coeff,anchor)
    nps=max(24,math.ceil(4.2*(D[0]/(24*tol))**.25))
    nts=max(12,math.ceil(float(1-tmin)*(D[2]/(24*tol))**.25))
    grid=np.array([4.2/nps,2*np.pi/nalpha,float(1-tmin)/nts])
    weights=np.array([1.,2.,2.5])
    losses=sum(D*grid**4*np.array([1/24,9/384,1/24])*weights+1e-10)
    alpha=shadow.reducer(coeff,nalpha)
    pp=[-shadow.WIDTH+2*shadow.WIDTH*j/nps for j in range(nps+1)]
    d2=np.zeros(3); layers=[]; result=10.
    for j in range(nts+1):
        t=tmin+(1-tmin)*j/nts
        field=shadow.slice_field(R,t,alpha,anchor,pp)
        d2[0]=max(d2[0],np.max(abs(field[:-2]+field[2:]-2*field[1:-1])))
        d2[1]=max(d2[1],np.max(abs(np.roll(field,1,axis=1)+np.roll(field,-1,axis=1)-2*field)))
        if len(layers)>=2:d2[2]=max(d2[2],np.max(abs(field+layers[-2]-2*layers[-1])))
        layers.append(field)
        if len(layers)>4: layers.pop(0)
        if len(layers)==4:
            result=min(result,bezier_cells(layers,-1))
            if j==3: result=min(result,bezier_cells(layers,0))
            if j==nts: result=min(result,bezier_cells(layers,-2))
    surplus=np.dot(d2,np.array([.30,.125,.30])*weights)
    # Physical model <5e-7+3.68e-7+4.57e-9+4e-11, plus <2e-7 rounding.
    guard = min(.0008-surplus,result)-losses-1.1e-6
    print("band",a,b,"grid",nps,nalpha,nts,"Bernstein",result,"surplus",surplus,"Taylor",losses,"native lower",guard,flush=True)
    return guard


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--bands",nargs="+",type=float,default=[6.621,6.625,6.629])
    parser.add_argument("--angles",type=int,default=4096)
    parser.add_argument("--tol",type=float,default=.000001)
    args=parser.parse_args()
    assert args.angles>=512 and args.angles&(args.angles-1)==0
    coeff=coefficient_bank()
    shadow.v.ctx.prec=448
    anchor=shadow.v.hankel_sequence(16*shadow.arb("2.7"),100)
    assert min([check(a,b,coeff,anchor,args.angles,args.tol) for a,b in zip(args.bands,args.bands[1:])])>0
