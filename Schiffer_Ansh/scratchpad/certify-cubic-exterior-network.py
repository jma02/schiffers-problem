"""Validate the fixed unit-incidence k=16 cubic oval exterior loops with Arb.

Use bundled Python and NumPy. Optionally set SCHIFFER_FLINT to a directory
containing python-flint. The proof and binary64 error budgets are in the
accompanying cubic-oval-exterior-network.md.
"""
import importlib.util
import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[2]
sys.path.insert(0, os.environ.get("SCHIFFER_FLINT", str(ROOT / ".publication/beam-validation-deps")))
import numpy as np
from flint import acb, arb, ctx

ctx.prec = 320
spec = importlib.util.spec_from_file_location("candidate", BASE/"cubic-oval-exterior-network.py")
candidate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(candidate)
pi = arb.pi()
eps = np.finfo(float).eps/2
assert eps == 2.0**-53
ii = acb(0,1)
a = [arb(b)*(ii*arb(phi)).exp() for b,phi in [(".32",".22"),(".16",".85"),(".045","-.41")]]
N = 16384
K = 16


def from_dyadic(z):
    return acb(float(z.real),float(z.imag))


def midpoint(z, radius):
    ans = complex(float(z.real),float(z.imag))
    assert abs(from_dyadic(ans)-z) < radius, (ans,z,radius)
    return ans


def wall(u):
    w = u.conjugate()
    return 2*u+w*(a[0]+w*(a[1]+w*a[2]))


def angular_nodes(count):
    return [(2*pi*ii*j/count).exp() for j in range(count)]


class Trial:
    def __init__(self):
        self.src,self.coeff,_,_=candidate.mfs(448,.9)
        assert sum(abs(from_dyadic(z)) for z in self.coeff)<556
        for u,z in zip(angular_nodes(len(self.src)),self.src):
            assert abs(from_dyadic(z)-arb('.9')*wall(u))<arb('1e-12')
        self._kernel_table()

    def _kernel_table(self):
        # Degree ten polynomials on |x-x0|<=1/32, x0=j/16.
        # Only used for sources/targets in |z|<=2.7.
        first,last,degree=32,1344,10
        self.first=first
        self.table=np.empty((last-first+1,degree+1),complex)
        for j in range(first,last+1):
            x=arb(j)/16
            b=[acb(-x.bessel_y(0),x.bessel_j(0))/4,
               acb(x.bessel_y(1),-x.bessel_j(1))/4]
            for n in range(degree-1):
                b.append(-((n+1)**2*b[n+1]+x*b[n]+(b[n-1] if n else 0))
                         /(x*(n+1)*(n+2)))
            self.table[j-first]=[midpoint(y,arb("5e-17")) for y in b]
        assert np.max(abs(self.table)) < .24

    def at(self, points):
        # points are binary64 approximations with true Euclidean error <2e-15.
        z=np.asarray(points).ravel()
        out=np.empty(len(z),complex)
        for j in range(0,len(z),64):
            v=z[j:j+64]
            dx=v.real[:,None]-self.src.real
            dy=v.imag[:,None]-self.src.imag
            x=16*np.sqrt(dx*dx+dy*dy)
            addr=np.rint(16*x).astype(int)
            assert addr.min()>=self.first and addr.max()<self.first+len(self.table)
            dt=x-addr/16
            addr-=self.first
            h=self.table[addr,-1]
            for p in range(self.table.shape[1]-2,-1,-1):
                h=h*dt+self.table[addr,p]
            terms=h*self.coeff
            # Fixed binary addition tree, no BLAS summation required.
            while terms.shape[1]>1:
                if terms.shape[1]%2:
                    terms=np.pad(terms,((0,0),(0,1)))
                terms=terms[:,::2]+terms[:,1::2]
            out[j:j+len(v)]=unit_exp(16*v.real)-terms[:,0]
        return out.reshape(np.asarray(points).shape)


def unit_exp(x):
    # Reduce to [-pi/4,pi/4], then use a degree-18 Taylor polynomial.
    quarter_pi=float(pi/2)
    which=np.rint(x/quarter_pi).astype(int)
    y=x-which*quarter_pi
    assert np.max(abs(y))<.786
    v=np.ones(np.shape(y),complex)
    for n in range(18,0,-1):
        v=1+(1j*y/n)*v
    return v*np.array([1,1j,-1,-1j])[which%4]


def network_input(nodes):
    walls=[wall(u) for u in nodes]
    orient=[z/abs(z) for z in walls]
    return walls,orient


def near(trial,nodes):
    walls,orient=network_input(nodes)
    # Holomorphic residual on |Im theta|<=1/32 from the previous exact bound.
    count=4096
    wall_sample=np.array([midpoint(z,arb('2e-15')) for z in walls[::N//count]])
    err=trial.at(wall_sample)
    delta=8.5e-11
    # Norm of exact sample vector <= norm of trial vector + uniform roundoff.
    rms=float(np.mean(abs(err)**2)**.5)+delta
    assert rms < 8.7e-11
    # The trapezoidal mean of |error|^2 differs from the angular integral
    # by <= 2*520^2/(exp(4096/32)-1).
    print('Boundary RMS upper',rms+1e-23,flush=True)
    clearance=arb(".01")
    low=arb('1.5'); speed=arb('2.775'); radius=arb('2.525')
    x=K*clearance
    H1=abs(acb(x.bessel_j(1),x.bessel_y(1)))
    H0=abs(acb(x.bessel_j(0),x.bessel_y(0)))
    reciprocal=2*2*pi*speed/low*(radius*K*H1/4+(arb('.5')+K*radius)*H0/4)
    assert reciprocal<1340
    physical=1.18e-7
    for j in range(1,11):
        points= [midpoint(((10-j)*z+j*arb('2.7')*w)/10,arb('2e-15'))
                 for z,w in zip(walls,orient)]
        values=trial.at(np.array(points))
        margin=candidate.interpolation_bound(values,1/128,500,delta)-physical
        print('inner ring',j,'lower',margin,flush=True)
        assert margin > 5e-6
    # Reuse the exact circular anchor in the usual polar parameter.
    anchor=np.array([midpoint(arb('2.7')*u,arb('2e-15')) for u in nodes])
    native=trial.at(anchor)
    incident=unit_exp(16*anchor.real)
    return incident-native


if __name__=="__main__":
    trial=Trial()
    nodes=angular_nodes(N)
    outgoing=near(trial,nodes)
