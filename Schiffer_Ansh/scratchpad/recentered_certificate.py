"""Outward-rounded certificate for the modal enclosure of a 3-D soft obstacle."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path
import sys
import numpy as np

root=next(p for p in Path(__file__).resolve().parents if (p/'soft_enclosure_check.py').exists())
sys.path.insert(0,str(root))
from soft_enclosure_check import hankel_square, regular, sin_cos
from soft_sphere_outer import I, down, up, sincos, hankel_poly, norm_poly


A=F(11,5)
L=16
ETAS=[F(i,4) for i in (9,5,13,17,7,21,25,33,41,6,8,10,11,15)]
TAIL_ERROR=F(1,2**24)


def exact_interval(low,high=None):
    return I(down(float(low)),up(float(low if high is None else high)))


@lru_cache(maxsize=None)
def weights(eta):
    sine,cosine=sin_cos(A)
    ms=[(cosine[0]/A,cosine[1]/A),
        (cosine[0]/A**2+sine[0]/A,cosine[1]/A**2+sine[1]/A)]
    for l in range(1,L):
        u,v=ms[-2:]
        ms.append(((2*l+1)*v[0]/A-u[1],(2*l+1)*v[1]/A-u[0]))
    assert ms[0][1]<0<ms[1][0] and ms[2][0]>2*ms[1][1]/A
    assert ms[3][0]>3*ms[2][1]/A
    # For l>=3 one has m_{l+1}/m_l >=(l+1)/a by induction.
    terms=[]
    high_weights=[]
    for l in range(L):
        jl,ju=regular(l,A)
        ml,mu=ms[l]
        q0=ml/(ju if ml>=0 else jl)
        q1=mu/(jl if mu>=0 else ju)
        assert jl>0 and q0+eta>0
        low,high=(2*l+1)/(q1+eta),(2*l+1)/(q0+eta)
        terms.append(exact_interval(low,high))
        high_weights.append(high)
    tail0=(2*L+1)*regular(L,A)[1]/ms[L][0]
    tail1=tail0*hankel_square(L,F(4))
    assert A**2/((2*L+1)*(L+1)*(1-A**2/(2*(2*L+3))))<F(1,2)
    ratio=2*A**2*(F(1,4)+F(1,2*L+1))**2/(1-A**2/(2*(2*L+3)))
    assert ratio<F(7,8)
    tail0*=2
    tail1*=8
    assert (1+eta**2)*tail0*tail1/4<TAIL_ERROR**2
    first=sum(high_weights)+tail0
    far=sum(w*hankel_square(l,F(14)) for l,w in enumerate(high_weights))+tail1
    return terms, exact_interval(first),exact_interval(tail1), (1+eta**2)*first*far


def minabs(z):
    return np.maximum(0.,np.maximum(z.l,-z.h))


def cylindrical_j_lower(order,x):
    term=(x/2)**order/factorial(order)
    partial=term
    for n in range(1,16):
        term*=-x*x/(4*n*(order+n))
        partial+=term
    assert x*x<4*16*(order+16)
    return partial


def outside_possible(boxes):
    r=I(boxes[:,0],boxes[:,1])
    m=I(boxes[:,2],boxes[:,3])
    z=r*m
    rho_squared=(r*r)*(1.-m*m)
    return (z.h>=6.5)|(z.l<=-4.375)|(rho_squared.h>=16.)


def prove(boxes,eta):
    r=I(boxes[:,0],boxes[:,1])
    m=I(boxes[:,2],boxes[:,3])
    inv=1/r
    t=exact_interval(eta)
    a,first,tail,_=weights(eta)
    sr,si,second=I(0.),I(0.),tail
    p0,p=I(0.),I(1.)
    for l in range(L):
        hr,hi=hankel_poly(l,inv)
        sr+=a[l]*p*hr
        si+=a[l]*p*hi
        second+=a[l]*norm_poly(l,inv)*inv*inv
        p0,p=p,(((2*l+1)*m*p-l*p0)/(l+1)).bounded(-1,1)
    rad2=(1+t*t)*first*second/4
    sn,cs=sincos(r*(1-m))
    re=cs-(sr+t*si)*inv/2
    im=-sn+(t*sr-si)*inv/2
    lower=down(down(minabs(re)**2)+down(minabs(im)**2))
    ep=exact_interval(TAIL_ERROR)
    return lower>(rad2+ep*(1+rad2)+ep*ep).h


def check():
    assert weights(F(9,4))[3]<1   # |w|<1 for every r>=14, without centering.
    # hankel_poly uses integer coefficients directly in binary64 additions.
    assert factorial(2*(L-1))//(2**(L-1)*factorial(L-1))<2**53
    # Bounds j0,1>2.4, j1,1>3.83 give lambda3>1 in this cylinder.
    assert cylindrical_j_lower(0,F(24,10))>0
    assert cylindrical_j_lower(1,F(383,100))>0
    length=F(87,8)
    pisq=F(31415,10000)**2
    assert (F(383,100)/4)**2+pisq/length**2>1
    assert (F(24,10)/4)**2+9*pisq/length**2>1
    rs=np.arange(64,224)/16
    ms=np.arange(-128,128)/128
    left=np.stack(np.meshgrid(rs,ms,indexing='ij'),axis=-1).reshape((-1,2))
    boxes=np.column_stack([left[:,0],left[:,0]+1/16,left[:,1],left[:,1]+1/128])
    for level in range(15):
        boxes=boxes[outside_possible(boxes)]
        count=len(boxes)
        for eta in ETAS:
            if len(boxes)==0: break
            boxes=boxes[~prove(boxes,eta)]
        print(f'level {level}: {count} boxes tested, {len(boxes)} remaining',flush=True)
        if not len(boxes): return
        for i in (0,2):
            mid=.5*(boxes[:,i]+boxes[:,i+1])
            upper=boxes.copy()
            boxes[:,i+1]=mid
            upper[:,i]=mid
            boxes=np.concatenate([boxes,upper])
    raise RuntimeError('unfinished subdivision')


if __name__=='__main__':
    check()
