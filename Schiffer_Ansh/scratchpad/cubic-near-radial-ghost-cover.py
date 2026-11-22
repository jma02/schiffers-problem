"""Bound bearing widths of any detached soft component at every incidence (k=16)."""
import argparse
import importlib.util
import math
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("surrogate",HERE/"cubic-near-radial-surrogate.py")
near=importlib.util.module_from_spec(spec);spec.loader.exec_module(near)
rad=near.rad;v=rad.v;arb=v.arb
N=rad.N


def average_matrix(n):
    # A_j(x)=(1-x)^(-1) int_x^1 T_j is a convex combination of T_i.
    vals=np.zeros((n,n))
    vals[0,0]=1
    vals[0,1]=vals[1,1]=.5
    for j in range(2,n):
        for i in range(1,j):
            vals[i,j]=2*i/(j*j-1)
        vals[j,j]=1/(j+1)
    return vals


def grid_size(c,j,h,l,tolerance):
    # Scalar uniform remainder per tensor axis, both complex components.
    sizes=np.array([np.pi,2*np.pi,3.72])
    marg=[np.sum(abs(c),axis=tuple(q for q in range(3) if q!=s)) for s in range(3)]
    deriv=[1.000001*sum(a*abs(z.astype(float))**N) for a,z in zip(marg,[j,h,l])]
    div=2**(N-2)*math.factorial(N)
    counts=np.ceil(sizes/2*(np.array(deriv)/(div*tolerance))**(1/N)).astype(int)
    losses=sorted(np.array(deriv)*(sizes/(2*counts))**N/div,reverse=True)
    return counts,sum(e*6**i for i,e in enumerate(losses))


def local_table(left,right,count,degrees,nodes,matrix,cosine=False):
    out=[]
    for row in rad.grid(left,right,count,nodes):
        points=np.array([float(a) for a in row])
        base=v.unit_exp(points[:,None]*degrees)
        if cosine:base=base.real
        out.append(matrix@base)
    return np.array(out)


class Angles:
    def __init__(self):
        self.n=65536
        self.lower=np.full(self.n,np.inf)
        self.upper=np.full(self.n,-np.inf)
        self.total=0
        self.cache={}

    def add(self,box):
        (_, (t0,t1),(g0,g1))=box
        tm=(t0+t1)/2
        if tm not in self.cache:
            u=(v.ii*arb(tm)).exp()
            self.cache[tm]=float((v.wall(u)*u.conjugate()).arg())
        relative=self.cache[tm]
        e=(t1-t0)/2+1e-9
        left=math.floor((t0+g0-1e-9)*self.n/(2*np.pi))
        right=math.floor((t1+g1+1e-9)*self.n/(2*np.pi))
        inds=np.arange(left,right+1)%self.n
        self.lower[inds]=np.minimum(self.lower[inds],relative-e-g1)
        self.upper[inds]=np.maximum(self.upper[inds],relative+e-g0)
        self.total+=1

    def width(self):
        ok=self.upper>=self.lower
        return max(self.upper[ok]-self.lower[ok],default=0.)


def cover(c,box,ang,threshold,restr,depth=0):
    assert np.sum(abs(c))<3000
    bound=rad.lower(c)-8e-9
    if bound>threshold:
        return 1,depth
    widths=[hi-lo for lo,hi in box]
    if max(widths[1:])<.0011:
        ang.add(box)
        return 1,depth
    weights=np.array([np.sum(abs(np.take(c,range(1,N),axis=i))) for i in range(3)])
    for i in (1,2):
        if widths[i]<.0011:weights[i]=0
    if widths[0]<.003:weights[0]=0
    axis=int(np.argmax(weights))
    assert depth<45 and weights[axis]>0
    l,h=box[axis];mid=(l+h)/2
    # Positive Chebyshev coordinate is the earlier physical endpoint.
    lower=list(box);upper=list(box);lower[axis]=(l,mid);upper[axis]=(mid,h)
    n1,d1=cover(rad.transform(c,restr[1],axis),lower,ang,threshold,restr,depth+1)
    n2,d2=cover(rad.transform(c,restr[0],axis),upper,ang,threshold,restr,depth+1)
    return n1+n2,max(d1,d2)


def run(path,start,end,tol,physical,save):
    c=near.load_model(path);j=np.arange(len(c));h=np.arange(-110,111);l=near.INC
    counts,loss=grid_size(c,j,h,l,tol)
    nr,nt,ng=counts
    threshold=physical+1.415*loss+2e-6
    print("b theta gamma counts",counts,"per component interpolation",loss,"Euclidean threshold",threshold,flush=True)
    roots,mat=rad.lobatto()
    br=local_table(arb(0),v.pi,nr,j,roots,mat,True)
    tr=local_table(arb(0),2*v.pi,nt,h,roots,mat)
    gr=local_table(arb("-1.86"),arb("1.86"),ng,-l,roots,mat)
    sums=[np.max(np.sum(abs(a),axis=1)) for a in (br,tr,gr)]
    print("max local transform column L1",sums,flush=True)
    assert max(sums)<3.6
    gr=gr.reshape(-1,len(l)).T.copy()
    br=np.concatenate([br,br@average_matrix(len(c))],axis=1).reshape(-1,len(c)).copy()
    restrict=[rad.restriction(-1),rad.restriction(1)]
    angles=Angles();total=0;depth=0
    for it in range(start,min(nt,end)):
        # theta-box by spatial Fourier mode; first contract h, then l.
        th=(tr[it]@np.moveaxis(c,1,0).reshape(len(h),-1)).reshape(N,len(j),len(l))
        bg=(th.reshape(-1,len(l))@gr).reshape(N,len(j),ng,N).transpose(1,0,2,3)
        block=(br@bg.reshape(len(j),-1)).reshape(nr,2,N,N,ng,N)
        for ir in range(nr):
            for ig in range(ng):
                four=block[ir,:,:,:,ig,:].transpose(1,2,3,0)
                assert np.sum(abs(four))<3000
                box=[(ir*np.pi/nr,(ir+1)*np.pi/nr),
                     (it*2*np.pi/nt,(it+1)*2*np.pi/nt),
                     (-1.86+ig*3.72/ng,-1.86+(ig+1)*3.72/ng)]
                n,m=cover(four,box,angles,threshold,restrict)
                total+=n;depth=max(depth,m)
        if it%4==0 or it+1==min(nt,end):
            print("theta through",it,"leaves",total,"max depth",depth,"possible",angles.total,"worst width",angles.width(),flush=True)
    if save:
        np.savez_compressed(save,lower=angles.lower,upper=angles.upper,range=(start,min(nt,end)),count=nt)
    print("FINAL range",start,min(nt,end),"of",nt,"possible leaves",angles.total,"width",angles.width(),flush=True)
    return angles.width()<.02945


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("model",type=Path)
    parser.add_argument("--range",type=int,nargs=2,default=[0,10000])
    parser.add_argument("--tol",type=float,default=1e-7)
    parser.add_argument("--physical",type=float,default=8e-6)
    parser.add_argument("--save",type=Path)
    args=parser.parse_args()
    if not run(args.model,*args.range,args.tol,args.physical,args.save):raise SystemExit(1)
