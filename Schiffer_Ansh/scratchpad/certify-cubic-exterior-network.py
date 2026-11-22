"""Validate the fixed unit-incidence k=16 cubic oval exterior loops with Arb.

Use bundled Python and NumPy. Optionally set SCHIFFER_FLINT to a directory
containing python-flint. The proof and binary64 error budgets are in the
accompanying cubic-oval-exterior-network.md.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
BASE = Path(__file__).resolve().parent
SCRATCH = next(p for p in (BASE,*BASE.parents) if (p/'gaussian-beam-nested-ovals.py').is_file())
sys.path.insert(0, os.environ.get("SCHIFFER_FLINT", str(SCRATCH.parent / ".publication/beam-validation-deps")))
import numpy as np
from flint import acb, arb, ctx

ctx.prec = 320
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


def circle_lower(values, width, maxmod, sample_error):
    next_value=np.roll(values,-1,axis=-1)
    dv=next_value-values
    mix=np.clip(-np.real(values*np.conj(dv))/np.maximum(abs(dv)**2,1e-40),0,1)
    mid=values+mix*dv
    direction=mid/np.maximum(abs(mid),1e-30)
    chord=np.minimum(np.real(values*np.conj(direction)),np.real(next_value*np.conj(direction)))
    sec=abs(next_value+np.roll(values,1,axis=-1)-2*values)
    worst=np.maximum.reduce([np.roll(sec,j,axis=-1) for j in range(-4,4)])
    h=2*np.pi/values.shape[-1]
    truncation=3600*maxmod*(h/width)**10
    return np.min(chord-1.856*worst,axis=-1)-truncation-10*sample_error-1e-12


class Trial:
    def __init__(self):
        frozen=(SCRATCH/'soft-cubic-mfs448-trial.json').read_bytes()
        digest='b339cce002e99313765e9a445fd0cf0784c7c845a5ecca45d75afa9c8537036b'
        assert any(hashlib.sha256(v).hexdigest()==digest for v in (frozen,frozen.replace(b'\r\n',b'\n'),frozen.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n')))
        data=json.loads(frozen)
        data_array=lambda label: np.array([complex(float.fromhex(x),float.fromhex(y)) for x,y in data[label]])
        self.src,self.coeff=data_array('sources'),data_array('coefficients')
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

    def at(self, points, connector=False):
        # points are binary64 approximations with true Euclidean error <2e-15.
        z=np.asarray(points).ravel()
        out=np.empty(len(z),complex)
        for j in range(0,len(z),64):
            v=z[j:j+64]
            dx=v.real[:,None]-self.src.real
            dy=v.imag[:,None]-self.src.imag
            x=16*np.sqrt(dx*dx+dy*dy)
            addr=np.rint(16*x).astype(int)
            assert addr.min()>=self.first
            large=x>=80
            assert connector or not np.any(large)
            addr=np.minimum(addr,self.first+len(self.table)-1)
            dt=x-addr/16
            dt[large]=0
            addr-=self.first
            h=self.table[addr,-1]
            for p in range(self.table.shape[1]-2,-1,-1):
                h=h*dt+self.table[addr,p]
            if connector and np.any(large):
                xx=x[large]
                h[large]=.25j*np.sqrt(2/(np.pi*xx))*unit_exp(xx-np.pi/4)*(1-1j/(8*xx))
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
        margin=circle_lower(values,1/128,500,delta)-physical
        print('inner ring',j,'lower',margin,flush=True)
        assert margin > 5e-6
    # Reuse the exact circular anchor in the usual polar parameter.
    anchor=np.array([midpoint(arb('2.7')*u,arb('2e-15')) for u in nodes])
    native=trial.at(anchor)
    incident=unit_exp(16*anchor.real)
    return incident-native


def radix_transform(input_vector, twiddles, sign):
    # In-place radix-two butterflies; each twiddle's disk error is <=1.3e-16.
    out=np.asarray(input_vector)
    n=out.shape[-1]
    p=n.bit_length()-1
    assert 2**p==n
    bit=np.array([int(format(j,'0'+str(p)+'b')[::-1],2) for j in range(n)])
    out=out[...,bit].copy()
    for stage in range(p):
        half=2**stage
        t=twiddles[:n//2:n//(2*half)]
        if sign<0: t=t.conjugate()
        block=out.reshape(*out.shape[:-1],n//(2*half),2*half)
        a=block[...,:half].copy(); b=block[...,half:]*t
        block[...,:half]=a+b; block[...,half:]=a-b
    return out


def hankel_sequence(argument, degree):
    h=[acb(argument.bessel_j(j),argument.bessel_y(j)) for j in (0,1)]
    for j in range(1,degree): h.append((2*j/argument)*h[-1]-h[-2])
    return h


def far(native, angular):
    deg=320
    modes=np.arange(-deg,deg+1)
    roots=np.array([midpoint(v,arb('1.3e-16')) for v in angular])
    b=radix_transform(native,roots,-1)[modes%N]/N
    assert np.sum(abs(b))<6
    # Uniform circular angular tail bound at 2.7; all later ratios <=1.
    tail=2*arb(18000)*(-arb(deg+1)/8).exp()/(1-(-arb(1)/8).exp())
    assert tail < arb('1.3e-12')
    # Higher precision for the interval forward recurrence to order 320,
    # including the oscillatory/transition regimes.
    ctx.prec=1024
    anchor=hankel_sequence(16*arb('2.7'),deg)
    worst=10; lim=10
    for first in range(0,458,16):
        js=range(first,min(458,first+16)); radii=np.array([(54+3*j)/20 for j in js])
        vals=np.zeros((len(radii),N),complex)
        for row,j in enumerate(js):
            hr=hankel_sequence(16*arb(54+3*j)/20,deg)
            ratio=np.array([midpoint(v/w,arb('1e-15')) for v,w in zip(hr,anchor)])
            vals[row,modes%N]=b*ratio[abs(modes)]
            if j==457: lim=float(np.sum(abs(vals[row])))
        scattered=radix_transform(vals,roots,1)
        values=unit_exp(16*radii[:,None]*roots.real)-scattered
        widths=np.minimum(.06,8/(16*radii))
        lower=circle_lower(values,widths,5000,6.5e-8)-1.18e-7
        worst=min(worst,np.min(lower))
    ctx.prec=320
    assert lim+6.5e-8+1.18e-7 < .993
    assert worst > 1.8e-5
    print('outer circles: minimum certified bound',worst,'outgoing final bound',lim+6.5e-8+1.18e-7,flush=True)


def connector(trial):
    direction=wall((ii*2*pi*17/64).exp()); r_wall=abs(direction); direction/=r_wall
    r_start=(9*r_wall+arb('2.7'))/10
    h=arb(1)/256
    assert r_start-r_wall>5*h
    num=int(float((arb('71.25')-r_start)/h))+2
    pts=[midpoint((r_start+j*h)*direction,arb('2e-14')) for j in range(-4,num+5)]
    v=trial.at(np.array(pts),connector=True)
    a=v[4:-5]; b=v[5:-4]
    rough=.5*(abs(a+b)-abs(a-b))
    sec=abs(np.diff(v,2)); reject=np.maximum.reduce([sec[j:j+len(rough)] for j in range(8)])
    tail=3600*300*(float(h)/.06)**10
    margin=min(rough-1.856*reject)-tail-10*.00016-1.18e-7
    print('radial connector lower',margin,flush=True)
    assert margin>.35


if __name__=="__main__":
    trial=Trial()
    nodes=angular_nodes(N)
    outgoing=near(trial,nodes)
    connector(trial)
    far(outgoing,nodes)
