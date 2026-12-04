"""Numerical axial continuation by the even hyperbolic Cauchy formula."""
import argparse
import runpy
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.chebyshev import chebval, chebfit

D=runpy.run_path(str(Path(__file__).with_name("trilobe-67-native-zero-scan.py")))
N,n,k,H,C,scale=[D[q] for q in ("N","n","k","hankel","weights","scale")]
b=.06
f=lambda w: w+b*w**4+b/w**2
fp=lambda w: 1+4*b*w**3-2*b/w**3
wcrit=(4*b/(1+np.sqrt(1+32*b*b)))**(1/3)
a=f(1)


def run(J=900,reverse=False):
    sign=-1 if reverse else 1
    cc=(C[0]@(sign**np.arange(C[0].shape[1])))*scale
    def physical(x):
        return np.exp(1j*sign*k*x)+H(k*x,N)@cc
    xmax=f(1/wcrit)
    nodes=np.cos(np.pi*np.arange(55)/54); x=a+(xmax-a)*(1+nodes)/2
    cp=chebfit(nodes,physical(x),54)
    def ext(x):return chebval(2*(x-a)/(xmax-a)-1,cp)
    def kernel(y,alpha,beta):
        # k t I1(k sqrt(T))/sqrt(T), T=(beta-y)(y-alpha).
        s=(k*k/4)*(beta-y)*(y-alpha);term=np.ones_like(y);out=term.copy()
        for n0 in range(1,32):
            term*=s/(n0*(n0+1));out+=term
        return k*k*(beta-alpha)/4*out
    w=np.linspace(1,wcrit,J+1)
    alpha=f(w);beta=f(1/w);ap=fp(w);dw=(1-wcrit)/J
    q=np.zeros(J+1,complex)
    nodes,weights=leggauss(72)
    for j in range(1,J+1):
        aa,bb=alpha[j],beta[j]
        y=a+(bb-a)*(1+nodes)/2
        known=np.sum(weights*kernel(y,aa,bb)*ext(y))*(bb-a)/2
        ker=kernel(alpha[:j+1],aa,bb)*ap[:j+1]*dw
        q[j]=(-ext(np.array([bb]))[0]-known-np.sum(ker[1:-1]*q[1:j]))/(1+ker[-1]/2)
    dq=np.gradient(q,w,edge_order=2)
    ratio=q[1:]/(1-w[1:])
    print("d",sign,"steps",J,"alpha,beta(focus)",alpha[-1],beta[-1],
          "min |g/(1-w)|, |d(g(alpha))/dw|",abs(ratio).min(),abs(dq).min(),flush=True)
    print("focus field, w derivative",q[-1],dq[-1],flush=True)
    for j in np.linspace(0,J,9).astype(int):print(w[j],alpha[j],q[j],dq[j],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument("--steps",type=int,default=900)
    a0=p.parse_args()
    for rev in (False,True):run(a0.steps,rev)
