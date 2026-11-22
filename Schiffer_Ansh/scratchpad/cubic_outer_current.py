"""Test the physical forward current of the unmodified cubic, k=16."""
import argparse
import math
import os
from pathlib import Path
import runpy

os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np

HERE=Path(__file__).resolve().parent
shared=runpy.run_path(str(HERE.parent/'geometry'/'cubic_shadow_bernstein.py'))
shadow=shared['shadow']; co=shadow.co; v=co.v; arb=v.arb
m=co.SPATIAL


def geometry(n,naa,phi_max):
    """Exact equiangular radial sample factors and relative-angle coordinates."""
    roots=v.angular_nodes(n)
    nodes=np.arange(-int(math.ceil(n*phi_max/(2*math.pi)))-4,int(math.ceil(n*phi_max/(2*math.pi)))+5)
    z=np.array([v.midpoint(roots[i%n],arb('1.3e-16')) for i in nodes]); phi=nodes*(2*math.pi/n)
    exponent=np.array([[v.midpoint(roots[(i*j)%n],arb('1.3e-16')) for j in m] for i in nodes])
    return phi,z,exponent


def field(R,alpha,anchor,geom):
    phi,z,P=geom; r=float(R); H=v.hankel_sequence(16*R,101)
    def factor(n,offset):
        # Signed integer-order ratio with denominator H_|n|.
        sign=(-1 if n<0 and n%2 else 1)*(-1 if n+offset<0 and (n+offset)%2 else 1)
        return v.midpoint(sign*H[abs(n+offset)]/anchor[abs(n)],arb('1e-14'))
    ratios=np.array([[factor(int(j),s) for j in m] for s in (0,1,-1)])
    incident=v.unit_exp(16*r*z.real)[:,None]
    U=incident-(P*ratios[0])@alpha
    plus=1j*incident+z[:,None]*((P*ratios[1])@alpha)
    minus=1j*incident-z.conj()[:,None]*((P*ratios[2])@alpha)
    vd=(plus+minus)/2; vt=(plus-minus)/(2j)
    return U,vd,vt


def quadratic(u,x,y):
    return np.imag(u.conj()*x)+.1*(abs(x)**2+abs(y)**2-abs(u)**2)


def main():
    ag=argparse.ArgumentParser();ag.add_argument('--a',default='2.7');ag.add_argument('--b',default='6');ag.add_argument('--phi',type=int,default=512);ag.add_argument('--alpha',type=int,default=512);ag.add_argument('--radial',type=int,default=132);args=ag.parse_args()
    v.ctx.prec=448; a,b=arb(args.a),arb(args.b)
    coeff=shared['coefficient_bank'](); anchor=v.hankel_sequence(16*arb('2.7'),100)
    alpha=shadow.reducer(coeff,args.alpha); geom=geometry(args.phi,args.alpha,math.asin(2.1/float(a)))
    best=10.;rat=10.; local=10.; where=None
    for i in range(args.radial+1):
        R=a+(b-a)*i/args.radial; f=field(R,alpha,anchor,geom); q=quadratic(*f); mass=sum(abs(x)**2 for x in f)
        mask=(np.abs(float(R)*geom[1].imag)<=2.10000001)[:,None]
        ii=np.unravel_index(np.argmin(np.where(mask,q,10.)),q.shape); low=q[ii]
        if low<best: best=low;where=(float(R),geom[0][ii[0]],ii[1]*2*math.pi/args.alpha,mass[ii])
        local=min(local,low);rat=min(rat,float(np.min(np.where(mask,q/mass,10.))))
        if i%20==0 or i==args.radial:
            print('pilot',i,float(R), 'section',local,'global',best,'min normalized',rat,'location',where,flush=True);local=10.

if __name__=='__main__':main()
