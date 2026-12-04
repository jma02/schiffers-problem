"""Select dyadic axial trial polynomials. The interval verifier uses only the frozen file."""
import json
from pathlib import Path
import runpy
import numpy as np
from numpy.polynomial import chebyshev as cheb
from numpy.polynomial.legendre import leggauss

D=runpy.run_path(str(Path(__file__).with_name("trilobe-67-axial-volterra-scan.py")))
N,n,k,H,C,scale,wcrit,a,f,fp=[D[x] for x in ("N","n","k","H","C","scale","wcrit","a","f","fp")]


def run(sign,degree=62):
    M=C[0].shape[1]-1
    c=(C[0]@(sign**np.arange(M+1)))*scale
    def physical(x): return np.exp(1j*sign*k*x)+H(k*x,N)@c
    xmax=f(1/wcrit);t=np.cos(np.pi*(np.arange(degree+1)+.5)/(degree+1))
    x=a+(xmax-a)*(1+t)/2;pa=physical(np.array([a]))[0]
    pp=cheb.chebfit(t,(physical(x)-pa)/(x-a),degree)
    def p(x):return (x-a)*cheb.chebval(2*(x-a)/(xmax-a)-1,pp)
    def K(y,A,B):
        z=k*k/4*(B-y)*(y-A);term=np.ones_like(z);v=term.copy()
        for l in range(1,40):
            term*=z/(l*(l+1));v+=term
        return k*k/4*(B-A)*v
    T=np.cos(np.pi*(np.arange(degree+1)+.5)/(degree+1))
    w=wcrit+(1-wcrit)*(1+T)/2
    z,weights=leggauss(112)
    mat=cheb.chebvander(T,degree);rhs=[]
    for j,ww in enumerate(w):
        A,B=f(ww),f(1/ww);x=a+(B-a)*(1+z)/2
        rhs.append((-p(B)-sum(weights*K(x,A,B)*p(x))*(B-a)/2)/(1-ww))
        v=ww+(1-ww)*(1+z)/2
        mat[j]+=((weights*K(f(v),A,B)*fp(v)*(1-v))/2)@cheb.chebvander(2*(v-wcrit)/(1-wcrit)-1,degree)
    qp=np.linalg.solve(mat,rhs)
    def pack(p):return [[v.real.hex(),v.imag.hex()] for v in p]
    return {"p":pack(pp),"q":pack(qp)}


if __name__=="__main__":
    Path(__file__).with_name("trilobe-67-axial-pair.json").write_text(
        json.dumps({str(s):run(s) for s in (-1,1)},separators=(",",":")))
