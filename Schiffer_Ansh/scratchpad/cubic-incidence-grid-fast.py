"""Validated radix-two tensor FFT of the interval wall spectrum.

All complex rotations are rounded from 144-bit Arb enclosures and their
errors are checked. The explicit butterfly's global forward-error bound is
relative to the input l1 sum, with a separate underflow allowance.
"""

import importlib.util
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("resid",HERE/"cubic-incidence-modal-residual.py")
resid=importlib.util.module_from_spec(spec)
spec.loader.exec_module(resid)
from flint import acb,arb


def plan(n):
    assert n>1 and not n&(n-1)
    bits=n.bit_length()-1
    perm=np.array([int(f"{j:0{bits}b}"[::-1],2) for j in range(n)])
    rotations=[]
    for h in range(1,bits+1):
        size=2**h
        layer=[]
        for j in range(size//2):
            exact=(acb(0,-2)*arb.pi()*j/size).exp()
            c=complex(exact)
            assert abs(exact-acb(c.real,c.imag))<arb(2)**-50
            layer.append(c)
        rotations.append(np.array(layer,dtype=complex))
    return perm,rotations


def fft(x,recipe):
    perm,rotations=recipe
    out=x[:,perm].copy()
    batches,n=out.shape
    for layer in rotations:
        width=len(layer)
        a=out.reshape(batches,-1,2*width)
        # Only IEEE binary64 multiplication and addition, with twiddles
        # bracketed above. Each butterfly contributes <= 2^-46 times the
        # sum of the magnitudes of its two inputs (plus underflow).
        first=a[:,:,:width].copy()
        b=a[:,:,width:]
        real=b.real*layer.real-b.imag*layer.imag
        imag=b.real*layer.imag+b.imag*layer.real
        a[:,:,:width].real=first.real+real
        a[:,:,:width].imag=first.imag+imag
        b.real=first.real-real
        b.imag=first.imag-imag
    return out


def mod(v):
    return np.sqrt(v.real*v.real+v.imag*v.imag)


def check(path,angular=512,spatial=4096,wall_order=512):
    data=np.load(path)
    center=data["center"]
    rad=data["uncertainty"]
    nm,n=center.shape
    limit=(nm-1)//2
    modes=np.arange(-limit,limit+1)
    freq=np.arange(n)
    freq[n//2:]-=n
    active=np.abs(freq)<=wall_order
    orders=freq[active]
    np.testing.assert_equal(nm,2*limit+1)
    assert max(n,angular,spatial)<=16384 and nm*n<4_000_000
    assert wall_order*2<spatial and 2*limit<angular
    # Relative error for summed nonnegative quantities includes every add
    # even with serial summation and accommodates rounded midpoint conversion.
    up=1.0000001
    corr=rad+2**-49*(abs(center.real)+abs(center.imag)+rad)+1e-290
    spread=mod(center)+corr
    optical=np.zeros((len(orders),angular),complex)
    optical[:,modes%angular]=center[:,active].T
    phases=fft(optical,plan(angular)).T
    angle_plan=plan(spatial)
    angular_packet=1-(arb.pi()*limit/angular)**2/2
    spatial_packet=1-(arb.pi()*wall_order/spatial)**2/2
    limits=[]
    l2=[]
    for j in range(3):
        weight=abs(freq)**j
        # The phase and wall transforms total at most 28 butterfly stages;
        # (1+2^-46)^28-1 < 1e-12. The separately rounded factors (in)^j
        # fit inside the relaxed 1e-11. Each all-underflow tree costs <1e-285.
        l1=float(np.sum(spread[:,active]*weight[active]))*up+1e-270
        error=float(np.sum(corr[:,active]*weight[active]))*up+1e-11*l1+1e-270
        omitted=float(np.sum(spread[:,~active]*weight[~active]))*up+1e-270
        exterior=(arb(float(data["tail"][j]))+arb(float(data["extra"][j])))*(1+arb(2)**-49)
        peak,rms=0.,0.
        weighted=phases*(1j*orders)**j
        for start in range(0,angular,16):
            block=weighted[start:start+16]
            buf=np.zeros((len(block),spatial),complex)
            buf[:,(-orders)%spatial]=block
            result=fft(buf,angle_plan)
            peak=max(peak,float(mod(result).max()))
            rms=max(rms,float(np.sqrt(np.sum(mod(block)**2,axis=1)).max()))
        limits.append((arb(peak*up+error)+arb("1e-265"))/(angular_packet*spatial_packet)
                      +arb(omitted)+exterior)
        l2.append((arb(rms*up+error)+arb("1e-265"))/angular_packet+arb(omitted)+exterior)
    print("Certified uniform wall derivative suprema:",*[float(v.upper()) for v in limits],flush=True)
    print("Certified uniform wall parameter RMS:",*[float(v.upper()) for v in l2],flush=True)
    bounds=resid.physical_rms_bound(limits,l2[:2])
    print("True uniform real exterior gradient error on B4:",bounds.upper(),flush=True)
    return limits,l2,bounds


if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"cubic-incidence-mfs448-wall-spectrum.npz"
    upper,_,gradient=check(path)
    if path.name=="cubic-incidence-mfs448-wall-spectrum.npz":
        assert upper[0]<arb("3.309e-11") and gradient<arb("3.197e-6")
