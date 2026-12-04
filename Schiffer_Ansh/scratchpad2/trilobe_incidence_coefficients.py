"""Select one outgoing Fourier bank for the fixed trilobe and all incident directions."""
import ctypes
import json
import os
from pathlib import Path
import numpy as np
from trilobe_rayleigh_trial import hankel


def J_modes(arguments,M):
    lib=ctypes.CDLL('ucrtbase.dll') if os.name=='nt' else ctypes.CDLL('libm.so.6')
    fn=getattr(lib,('_' if os.name=='nt' else '')+'jn');fn.argtypes=[ctypes.c_int,ctypes.c_double];fn.restype=ctypes.c_double
    return np.array([[fn(m,float(x)) for m in range(M+1)] for x in arguments])


def make(N=108,M=38,k=8.,filename='trilobe-incidence-coeffs.json'):
    th=np.linspace(0,np.pi,3*N+1);rho=1+.12*np.cos(3*th);n=np.arange(N+1);m=np.arange(M+1)
    H=hankel(k*rho,N)/hankel(np.array([k]),N)[0]*(.88**n)
    J=J_modes(k*rho,M); phase=2*(1j**m);phase[0]=1
    cs=[]
    for f in (np.cos,np.sin):
        include=0 if f is np.cos else 1
        A=H*f(th[:,None]*n); B=J*f(th[:,None]*m)*phase
        c=np.zeros((N+1,M+1),complex)
        for q in range(2):
            # The cosine/sine data of fixed positive order m only use n ≡ ±m mod 3.
            nm=n[(n>=include)&((n%3!=0) if q else (n%3==0))]
            mm=m[(m>=include)&((m%3!=0) if q else (m%3==0))]
            c[np.ix_(nm,mm)]=np.linalg.lstsq(A[:,nm],-B[:,mm],rcond=1e-15)[0]
        c[abs(c)<2e-15]=0
        cs.append(c)
    obj={'radial_degree':N,'incident_degree':M}
    for fam,C in zip(('cos','sin'),cs):
        for label,val in [('re',C.real),('im',C.imag)]: obj[fam+'_'+label]=[[v.hex() for v in row] for row in val]
    Path(__file__).with_name(filename).write_text(json.dumps(obj,separators=(',',':')))
    theta=np.linspace(0,2*np.pi,1441);r=1+.12*np.cos(3*theta);hh=hankel(k*r,N+1);h=hh[:,:-1]/hankel(np.array([k]),N)[0]*.88**n
    hp=(hh[:,:-1]*n/r[:,None]-k*hh[:,1:])/hankel(np.array([k]),N)[0]*.88**n
    JJ=J_modes(k*r,M)*phase
    err=0; qq=[]
    for f,C in zip((np.cos,np.sin),cs):
        v=(h*f(theta[:,None]*n))@C+JJ*f(theta[:,None]*m);err+=abs(v).sum(1)
        qq.append((hp*f(theta[:,None]*n))@C)
    delta=np.linspace(0,2*np.pi,361);sky=np.cos(theta[:,None]-delta);q=k*1j*sky*np.exp(k*1j*r[:,None]*sky)+qq[0]@np.cos(m[:,None]*delta)+qq[1]@np.sin(m[:,None]*delta)
    print('estimate sum of absolute residuals',np.max(err),'global min |Q|',abs(q).min(),'sampled second quotients angle/incidence',np.max(abs(q[2:]-2*q[1:-1]+q[:-2]))/(theta[1]**2),np.max(abs(q[:,2:]-2*q[:,1:-1]+q[:,:-2]))/(delta[1]**2))


if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('--k67',action='store_true')
    if ap.parse_args().k67:
        make(k=6.7,filename='trilobe-incidence-67-coeffs.json')
    else:
        make()
