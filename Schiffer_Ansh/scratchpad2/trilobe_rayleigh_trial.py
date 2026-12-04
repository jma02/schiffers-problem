"""Exploratory Rayleigh trial for the trilobe birth family, native incidence k=8."""
import ctypes
import os
import sys
import numpy as np


def hankel(x, N):
    lib = ctypes.CDLL('ucrtbase.dll') if os.name=='nt' else ctypes.CDLL('libm.so.6')
    hs=np.empty((len(x),N+1),complex)
    for l in [0,1]:
        pair=[]
        for nm in ['j','y']:
            fn=getattr(lib,('_' if os.name=='nt' else '')+nm+str(l))
            fn.argtypes=[ctypes.c_double];fn.restype=ctypes.c_double
            pair.append(np.fromiter((fn(float(xx)) for xx in x),dtype=float,count=len(x)))
        hs[:,l]=pair[0]+1j*pair[1]
    for l in range(1,N):
        hs[:,l+1]=(2*l/x)*hs[:,l]-hs[:,l-1]
    return hs


def geometry(th,t):
    rad=1+t*np.cos(3*th)
    return rad


def trial(t,N=90):
    n=np.arange(N+1)
    def make(th):
        r=geometry(th,t)
        h=hankel(8*r,N)
        return h*np.cos(th[:,None]*n)/hankel(np.array([8.]),N)[0],np.exp(8j*r*np.cos(th))
    th=np.linspace(0,np.pi,3*N+1);th2=np.linspace(0,np.pi,9*N+1)
    A,I=make(th);sc=np.max(abs(A),axis=0)
    c=np.linalg.lstsq(A/sc,-I,rcond=5e-16)[0]/sc
    B,I2=make(th2)
    print(f'{t:.4f} N{N} residual {np.max(abs(I2+B@c)):.3g} sumscaled {sum(abs(c)*sc):.3g} tail {sum(abs(c[-12:])*sc[-12:]):.3g}',flush=True)
    return c


if __name__=='__main__':
    for N in [48,72,96,120]:
        for t in [.05,.1,.112,.12,.13]:
            trial(t,N)
