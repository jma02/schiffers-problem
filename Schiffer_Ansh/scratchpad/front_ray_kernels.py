"""Checked midpoint tables for the real H0 kernel used in the ellipse test."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np

ROOT=next(p for p in Path(__file__).resolve().parents if (p/'winding_bessel.py').exists())
sys.path.insert(0,str(ROOT))
from winding_bessel import initial_pairs,add,scale


DEGREE=12


@lru_cache(maxsize=None)
def table():
    # The bin width is min(2^e,1)/32. For x>=1 the bins are uniform.
    centers=[]
    widths=[]
    for e in range(-7,0):
        base=F(2)**e
        for m in range(32):
            widths.append(base/32)
            centers.append(base+(m+F(1,2))*base/32)
    for m in range(9*32):
        widths.append(F(1,32))
        centers.append(1+(m+F(1,2))/32)
    data=np.zeros((len(centers),DEGREE+1),dtype=complex)
    for i,(c,width) in enumerate(zip(centers,widths)):
        both=initial_pairs(c)
        for family,(f,fp) in enumerate(both):
            series=[f,fp]
            for n in range(DEGREE-1):
                num=add(add(scale(series[n+1],(n+1)**2),scale(series[n],c)),series[n-1] if n else (F(0),F(0)))
                series.append(scale(num,-1/(c*(n+1)*(n+2))))
            h=width/2
            radius=min(c/2,F(1,2))
            ratio=h/radius
            B=max(abs(v) for pair in (f,fp) for v in pair)
            err=5*B*ratio**(DEGREE+1)/(1-ratio)
            absolute=F(0)
            for j,(low,high) in enumerate(series):
                mid=float((low+high)/2)
                err+=max(abs(F(mid)-low),abs(F(mid)-high))*h**j
                absolute+=abs(F(mid))*h**j
                if family==0: data[i,j]=mid
                else: data[i,j]+=1j*mid
            err+=F(3*DEGREE,2**53)*absolute+F(1,10**250)
            assert err<F(1,10**13)
            # Real-axis derivative bound, via the real ODE Gronwall argument.
            # Sup|(F,F')| <= B exp((1+1/(c-h))*h) < 1.05 B.
            assert (1+1/(c-h))*h<F(4,100)
            assert F(105,100)*B<100
            if c-h>=F(3,8):
                assert F(105,100)*B<F(5,2)
            if c-h>=F(3):
                assert F(105,100)*B<F(1,2)
    return np.asarray(centers,float),data


def hankel(x):
    assert np.all((x>=2**-7)&(x<10))
    centers,data=table()
    e=np.frexp(x)[1]-1
    idx=np.where(e<0,(e+7)*32+(np.ldexp(x,-e)-1)*32,224+(x-1)*32).astype(int)
    t=x-centers[idx]
    v=data[idx,DEGREE]
    for j in range(DEGREE-1,-1,-1):
        v=v*t+data[idx,j]
    return v


def grid(N,indices):
    """cos(2πj/N), sin(2πj/N); each error <2e-15 for power-of-two N."""
    assert N>=4 and N&(N-1)==0
    j=np.asarray(indices,dtype=np.int64)%N
    quadrant=(j+N//8)//(N//4)
    z=((j-quadrant*(N//4))/N)*(2*np.pi)
    z2=z*z
    sin=np.ones_like(z)
    cos=np.ones_like(z)
    for n in range(11,0,-1):
        sin=1-z2*sin/((2*n)*(2*n+1))
        cos=1-z2*cos/((2*n-1)*(2*n))
    sin*=z
    s=np.choose(quadrant%4,(sin,cos,-sin,-cos))
    c=np.choose(quadrant%4,(cos,-sin,-cos,sin))
    return c,s
