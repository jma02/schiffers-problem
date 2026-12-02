"""Exclude a farthest rival wall at r >= 32 using pressure and its angular derivative."""
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
trace = import_module("162-trace")
hankel = import_module("164-hankel")
ia = import_module("soft_disk_cert_ia")
Iv, Cx, const = ia.Iv, ia.Cx, ia.const
N = 16
ANCHOR = 32
RADIUS = F(23,10)
LAM = tuple(F(s) for s in ("5","6","7","8","9","10","11","12","13","14","16","18",
                            "20","22","24","26","28","32","36","40","48","64"))


def scaled_hankels(u):
    """i^n sqrt(r) exp(-ir) H_n(r), u=1/r, including its endpoint limit."""
    values = []
    u2 = u.sqr()
    for n in (0,1):
        p, q = Iv(0), Iv(0)
        for j in reversed(range(5)):
            # Include terms a_0,...,a_8 for P and a_1,...,a_9 for Q.
            p = p*u2 + const((-1)**j*ia._ak(2*j,n))
            q = q*u2 + const((-1)**j*ia._ak(2*j+1,n))
        q = q*u
        # The P,Q remainders at positive arguments have magnitude at most
        # the next omitted term for these orders. Use twice that bound.
        rem = Iv(1)
        for _ in range(10):
            rem = rem*u
        dp = rem*const(2*abs(ia._ak(10,n)))
        dq = rem*u*const(2*abs(ia._ak(11,n)))
        p = p + Iv(-dp.hi,dp.hi)
        q = q + Iv(-dq.hi,dq.hi)
        values.append(Cx(p+q,q-p)/ia.PI.sqrt())
    for n in range(1,N):
        values.append(values[-2]+values[-1].timesi()*(u*(2*n)))
    return values


@lru_cache(maxsize=8)
def certify_far_guard(radius=RADIUS):
    """Return True if every matching rival lies strictly inside the 32-disk."""
    radius = F(radius)
    assert 0 < radius <= RADIUS
    a = RADIUS                    # This disk also contains each smaller native solid.
    trace.verify_constants()
    rows,tails = trace.trace_data(a,LAM,F(32),N)
    bounds = []
    for re,im in hankel.point_enclosure(32,N):
        bounds.append(const(trace.usqrt(F(max(map(abs,re))**2+max(map(abs,im))**2,
                                           hankel.SCALE**2))))
    derivative = []
    for lam,weights,total in rows:
        center = sum((w*m*n for n,(w,m) in enumerate(zip(weights,bounds))),Iv(0))
        variance = sum((w*(m*n).sqr() for n,(w,m) in enumerate(zip(weights,bounds))),Iv(0))
        center += tails[1,1]*32
        variance += tails[2,2]*32**2
        factor = (1+lam.sqr()).sqrt()/2
        derivative.append(float((factor*(center+(total*variance).sqrt())).hi))
    d = Iv(min(derivative))
    # r |H_n|^2 decreases for n >= 1, and the monopole has angular derivative zero.
    # At a radial maximum, r*|sin theta| <= d*sqrt(32/r).
    count = 256
    u = Iv(np.arange(count)/(32*count),np.arange(1,count+1)/(32*count))
    z = scaled_hankels(u)
    sin2 = d.sqr()*32*u*u*u
    assert np.max(sin2.hi)<1
    cosine_lower = (1-sin2).sqrt()
    deficit = sin2/(1+cosine_lower)
    phase_deficit = d.sqr()*32*u.sqr()/(1+cosine_lower)
    assert np.max(phase_deficit.hi) < 1
    forward_wave = Cx(Iv((1-phase_deficit.sqr()/2).lo,np.ones(count)),
                      Iv(-phase_deficit.hi,np.zeros(count)))
    forward = np.full(count,-np.inf)
    backward = np.full(count,-np.inf)
    for lam,weights,total in rows:
        plus,minus = Cx(Iv(0)),Cx(Iv(0))
        variance = Iv(0)
        for n,(zn,w) in enumerate(zip(z,weights)):
            cn = Iv(np.maximum(-1,(1-deficit*n*n).lo),np.ones(count))
            term = zn*w*cn
            plus += term
            minus += term*(1 if n%2==0 else -1)
            variance += w*zn.abs2()
        scale = Cx(lam,Iv(1))*0.5
        var = ((1+lam.sqr())*total*(u*variance+tails[2,0])).sqrt()*0.5
        err = (1+lam.sqr()).sqrt()*tails[1,0]*0.5
        front = forward_wave-plus*u.sqrt()*scale
        rear = minus*u.sqrt()*scale
        forward = np.maximum(forward,(Iv(front.abslo())-var-err).lo)
        backward = np.maximum(backward,(1-Iv(rear.absup())-var-err).lo)
    assert np.all(forward>0) and np.all(backward>0), (min(forward),min(backward))
    print(f"r >= 32: radial wall excluded at kR <= {a}; angular cap bound {d.hi:.6f}; "
          f"front/back margins {min(forward):.6f}, {min(backward):.6f} (rounded).",
          flush=True)
    return True


if __name__ == "__main__":
    certify_far_guard()
