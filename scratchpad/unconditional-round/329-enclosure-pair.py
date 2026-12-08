"""Test simultaneous forward and rear supports of the two five-mode polygons."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from itertools import product
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
mixed = import_module("329-enclosure")
first = import_module("329-enclosure-high")
base = import_module("217-axial-pair")
cart = import_module("250-forward-projective")
w, Iv, Cx = base.w, base.Iv, base.Cx
BASE_RADIUS = mixed.HIGH
LAM = (32, 48, 64, 96, 160, 256, 512, 1024)
SCALES = (mixed.PRIOR, *first.SCALES[1:-1], F(123,128))
PARITY = (-1.)**np.arange(25)


@cache
def coefficients():
    base.RADIUS = BASE_RADIUS
    base.LAMS = LAM
    base.weights.cache_clear()
    return base.weights()


def pack(values):
    return w.cpack(values)


def mid(z):
    return z.re.mid()+1j*z.im.mid()


def real_positive(z):
    return Iv(z.absup())


def readings(symbol, side):
    c, s, p = symbol
    if side:
        def front(z):
            return pack([z[0], z[1], z[2], z[3]])
        return front(c), front(s)*side, front(p)

    def rear(z, parity):
        return pack([z[0]*parity, (z[1]*1.5-z[3])*parity])
    pp = base.conj(p[0])
    return rear(c, PARITY), rear(s, -PARITY), pack([pp, pp.timesi()])


@cache
def location(cell, side):
    with patch.multiple(cart, A=BASE_RADIUS, setup=lambda: (w,None)):
        center, corners, tails = cart.symbols(cell)
    C,S,P = readings(center, side)
    views = [readings(z,side) for z in corners]
    cc,ss,pp = (pack([v[i] for v in views]) for i in range(3))
    tail = [tails[2,0].sqrt()]
    if side:
        tail.extend([2*tails[2,2].sqrt(),4*tails[2,4].sqrt(),2*tails[2,2].sqrt()])
    else:
        tail.append(5*tails[2,2].sqrt())
    return (mid(C),mid(S),mid(P)), (cc,ss,pp),w.pack(tail)


def witnesses(f,r,t):
    q,mu,ell=coefficients()
    C,S,P=(np.concatenate([a,b],axis=0) for a,b in zip(f[0],r[0]))
    T=np.zeros((5,6));T[0,0]=T[1,1]=T[3,4]=T[4,5]=1
    if t is None:
        T=T[[0,1,3,4]]
    else:
        T[2,2]=1-t;T[2,3]=-t
    C,S,P=T@C,T@S,T@P
    M=P+mid(mu)@C.T
    Q=q.mid()
    G=np.einsum('in,ln,jn->lij',C,Q,C.conj())+np.einsum('in,ln,jn->lij',S,Q,S.conj())
    v=np.linalg.solve(G,M[:,:,None])[:,:,0]
    score=(M.conj()*v).sum(axis=1).real-(Q*abs(mid(ell))**2).sum(axis=1)
    if t is None:
        v=np.insert(v,2,0,axis=1)
    return [(int(i),v[i]) for i in np.argsort(-score)[:3]]


def contribution(data,v):
    C,S,P=data[1]
    def add(symbol, modes):
        return sum((symbol[:,j]*((v[j][:,None]) if modes else v[j]) for j in range(len(v))), Cx(Iv(0)))
    return add(C,True),add(S,True),add(P,False),sum((real_positive(v[j])*data[2][j] for j in range(len(v))),Iv(0))


def margin(front,rear,idx,dual,t):
    q,_,ell=coefficients()
    v=base.conj(w.boxed(dual))
    # A leading singleton broadcasts along the four spatial corners.
    v=[v[i:i+1] for i in range(5)]
    a=contribution(front,[v[0],v[1],v[2]*(1-t),v[2]*(-t)])
    b=contribution(rear,[v[3],v[4]])
    fc,fs,fp,ft=a;rc,rs,rp,rt=b
    c=ell[idx]+fc[:,None,:]+rc[None,:,:]
    s=fs[:,None,:]+rs[None,:,:]
    cost=base.isum(q[idx]*(c.abs2()+s.abs2()))
    tail=ft+rt+(LAM[idx]+1)*0.5*w.jets.tail_table(BASE_RADIUS,F(5,2))[0,0].sqrt()
    result=(2*(fp[:,None]+rp[None,:]).re-cost-tail.sqr()).lo
    assert np.all(np.isfinite(result))
    return float(result.min())


def curvature(f,r,lo=0.,hi=1.,depth=0):
    if depth==0:
        for idx,dual in witnesses(f,r,None):
            lower=margin(f,r,idx,dual,0.)
            if lower>0.01:return 1,lower
    ws=witnesses(f,r,(lo+hi)/2)
    for idx,dual in ws:
        lower=min(margin(f,r,idx,dual,t) for t in (lo,hi))
        if lower>0.01:
            return 1,lower
    if depth>=6 or max(margin(f,r,i,v,(lo+hi)/2) for i,v in ws)<=0.01:return None
    mid=(lo+hi)/2
    left=curvature(f,r,lo,mid,depth+1)
    if left:
        right=curvature(f,r,mid,hi,depth+1)
        if right:return left[0]+right[0],min(left[1],right[1])
    return None


@cache
def rear_rows():
    first.configure(SCALES)
    assert mixed.transitions()==first.PAIRS
    return [mixed.physical_region(i,6) for i in (5,6)]


def relevant(cell):
    l,r,b,t=cell
    # Rear physical x is minus its stored positive value.
    return any(all(min(-u*l,-u*r)+min(v*b,v*t)<=h for u,v,h in rows) for rows in rear_rows())


def initial():
    front0=mixed.BASE[0][2]
    xs=(first.SCALES[0]*front0,mixed.PRIOR*front0)
    fronts=[(*xs,F(a,16),F(b,16)) for a,b in ((16,17),(24,26))]
    step=F(1,2)
    rects=[(i*step,(i+1)*step,j*step,(j+1)*step) for i in range(7,14) for j in range(8)]
    for rows in rear_rows():
        vertices=mixed.vertices(rows)
        assert vertices and all(F(7,2)<=-x<=7 and 0<=y<=4 for x,y in vertices)
    rects=[c for c in rects if relevant(c)]
    return [(f,r,s) for f in fronts for r in rects for s in (-1,1)]


def check(task):
    f,r,side=task
    stack=[(f,r,0)]
    accepted=curves=0;lower=1e80
    while stack:
        f,r,depth=stack.pop()
        if not relevant(r):continue
        z=curvature(location(f,side),location(r,0))
        if z:
            accepted+=1;curves+=z[0];lower=min(lower,z[1]);continue
        if depth>=16:
            raise ValueError((f,r,side))
        cells=[f,r]
        choices=[(c[2*j+1]-c[2*j],i,j) for i,c in enumerate(cells) for j in range(2)]
        _,i,j=max(choices)
        c=cells[i];mid=(c[2*j]+c[2*j+1])/2
        for pos in (2*j,2*j+1):
            d=list(c);d[pos]=mid
            child=cells.copy();child[i]=tuple(d)
            stack.append((*child,depth+1))
    return accepted,curves,lower


def second_geometry():
    first.configure(SCALES)
    assert SCALES[0] == mixed.PRIOR
    assert all(h*h > BASE_RADIUS**2*(u*u+v*v) for u,v,h in mixed.MIXED)
    assert mixed.transitions() == first.PAIRS
    missing = mixed.unrecorded_eighths(BASE_RADIUS)
    allowed = {38: {0,1}, 40: {0,1,2,3}, 76: set(range(8)),
               85: {2,3,4,5}, 97: {4,5}}
    assert all(i in allowed and gaps <= allowed[i] for i,gaps in missing.items())
    panels = mixed.wall.panels()
    assert all(panels[i][1] == 0 for i in (38,40)) and panels[76][1] == 6
    transferable = [(3,1),(3,2),(5,4),(3,3)]
    corners = {pair: mixed.vertices(mixed.physical_region(*pair)) for pair in transferable}
    first.configure(first.GUARD_SCALES)
    for pair,points in corners.items():
        assert points
        rows = mixed.physical_region(*pair)
        assert all(u*x+v*y <= h for x,y in points for u,v,h in rows)


def second_spectrum():
    first.configure(SCALES)
    assert mixed.wall.spectrum.count(mixed.MIXED,F(1,26),F(1)) == ([3,2],38192)
    print("Second polygon: [3,2] on 38,192 upper cells.",flush=True)


def second_switch():
    first.configure(SCALES)
    assert mixed.support((BASE_RADIUS,0,1)) == (8691,8)
    print("Second polygon: forward cone transition on 8,691 boxes.",flush=True)


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=4)
    parser.add_argument("--only",type=int,help="only replay one spatial product root")
    parser.add_argument("--from-scratch", action="store_true",
                        help="also recompute the inherited coarse support and wall records")
    args=parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    first.verify_geometry()
    second_geometry()
    tasks=initial()
    assert len(tasks) == len(set(tasks)) == 72
    print("Product roots:",len(tasks),flush=True)
    if args.only is not None:
        if args.only not in range(len(tasks)):
            parser.error("invalid product root")
        print(tasks[args.only],check(tasks[args.only]),flush=True)
    else:
        mixed.wall.previous.base.proof.w.wall.verify_constants()
        with ProcessPoolExecutor(args.jobs) as pool:
            fixed = [pool.submit(first.spectrum), pool.submit(first.rear_wall),
                     pool.submit(second_spectrum), pool.submit(second_switch)]
            fixed += [pool.submit(first.cone_check,pair) for pair in first.GUARD_COUNTS]
            if args.from_scratch:
                fixed += [pool.submit(mixed.verify_prior_guards)]
                fixed += [pool.submit(mixed.old.replay,row) for row in mixed.old.records()
                          if row[0] >= BASE_RADIUS]
            pending = {pool.submit(check,task):i for i,task in enumerate(tasks)}
            spatial = curvature_leaves = 0
            lowest = float("inf")
            for future in as_completed(pending):
                i = pending[future]
                cells, leaves, bound = future.result()
                spatial += cells
                curvature_leaves += leaves
                lowest = min(lowest,bound)
                print(f"Product {i}: {cells} spatial cells, {leaves} curvature intervals, bound {bound:.8f}.",
                      flush=True)
            for future in fixed:
                future.result()
        assert lowest > 0.01
        print(f"All 72 products passed: {spatial} spatial cells, {curvature_leaves} curvature intervals, "
              f"minimum {lowest:.8f}.",flush=True)
        print("At most two one-wave candidates at true radius 296/125.",flush=True)
