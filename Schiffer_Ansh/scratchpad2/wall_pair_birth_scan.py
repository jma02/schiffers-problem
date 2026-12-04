"""Exploratory MFS scan of a mirror-preserving planar perturbation (binary64 only)."""
import ctypes
import os
import sys
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np


crt = ctypes.CDLL("ucrtbase.dll")
grid = np.arange(.1, 42, .0003)
table = []
for name in ("_j0", "_y0", "_j1", "_y1"):
    f = getattr(crt, name)
    f.argtypes = [ctypes.c_double]
    f.restype = ctypes.c_double
    table.append(np.fromiter((f(s) for s in grid), dtype=float, count=len(grid)))


def hankel(x, order=0):
    lo = np.floor((x-grid[0])/.0003).astype(int)
    if lo.min() < 0 or lo.max()+1 >= len(grid):
        raise ValueError("Bessel table range exceeded")
    s = (x-grid[0])/.0003-lo
    # Local four-point cubic interpolation; all calls stay clear of 0.1.
    values = table[2*order] + 1j*table[2*order+1]
    return (values[lo-1]*(-s*(s-1)*(s-2)/6)
            + values[lo]*((s+1)*(s-1)*(s-2)/2)
            + values[lo+1]*(-(s+1)*s*(s-2)/2)
            + values[lo+2]*((s+1)*s*(s-1)/6))


def scan(k, ell, amplitude):
    def radius(t):
        return 1 + amplitude*np.cos(ell*t)

    def point(t):
        return radius(t)*np.exp(1j*t)

    ns = 96
    sample = np.arange(4*ns)*2*np.pi/(4*ns)
    st = (np.arange(ns)+.19)*2*np.pi/ns
    sources = .73*point(st)
    wall = point(sample)
    H = hankel(k*abs(wall[:, None]-sources))
    incident = np.exp(1j*k*wall.real)
    c = np.linalg.lstsq(H, -incident, rcond=5e-13)[0]
    residual = np.max(abs(incident+H@c))
    validation = sample+np.pi/(4*ns)
    wall = point(validation)
    err = np.max(abs(np.exp(1j*k*wall.real)+hankel(k*abs(wall[:, None]-sources))@c))
    normal = (radius(validation)+1j*amplitude*ell*np.sin(ell*validation))*np.exp(1j*validation)
    normal /= abs(normal)
    delta = wall[:,None]-sources
    q = (1j*k*normal.real*np.exp(1j*k*wall.real)
         - (k*hankel(k*abs(delta),1)*(delta*normal[:,None].conjugate()).real/abs(delta))@c)
    ts = np.linspace(0,np.pi,181)
    ss = np.arange(.012,1.7,.018)
    u = np.empty((len(ss),len(ts)),complex)
    for j,s in enumerate(ss):
        p = (radius(ts)+s)*np.exp(1j*ts)
        u[j] = np.exp(1j*k*p.real)+hankel(k*abs(p[:,None]-sources))@c
    px = np.angle(u[1:,:]*u[:-1,:].conjugate())
    py = np.angle(u[:,1:]*u[:,:-1].conjugate())
    idx = np.rint((px[:,:-1]+py[1:,:]-px[:,1:]-py[:-1,:])/(2*np.pi))
    ii,jj = np.nonzero(idx)
    print(f"k={k:g} l={ell} a={amplitude:.3f} min|q| {abs(q).min():.5g}"
          f" resid {max(err,residual):.1e} cells {len(ii)}",
          [(round(ss[i],3),round(ts[j],3),int(idx[i,j])) for i,j in zip(ii[:5],jj[:5])],
          flush=True)


if __name__ == "__main__":
    k,ell = float(sys.argv[1]),int(sys.argv[2])
    for a in list(map(float,sys.argv[3:])) or [.02,.04,.06,.08,.1,.15,.2,.25,.3,.35,.4]:
        scan(k,ell,a)
