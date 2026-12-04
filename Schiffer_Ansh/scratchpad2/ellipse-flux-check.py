"""Physical wall conormal of the sound-soft 2:1 ellipse, axial incidence."""
from pathlib import Path
import ctypes
import sys
from time import perf_counter

import numpy as np


def initial_hankel(values):
    libc = ctypes.CDLL("ucrtbase" if sys.platform == "win32" else None)
    arrays = []
    for name in ("j0", "y0"):
        fun = getattr(libc, ("_" if sys.platform == "win32" else "") + name)
        fun.argtypes = [ctypes.c_double]
        fun.restype = ctypes.c_double
        arrays.append(np.fromiter((fun(float(x)) for x in values.flat), float,
                                  values.size).reshape(values.shape))
    return arrays[0] + 1j*arrays[1]


def init(k, number=96, radius=.7):
    t = 2*np.pi*np.arange(number)/number
    a, b = .75*radius + .25/radius, .75*radius - .25/radius
    sx, sy = a*np.cos(t), b*np.sin(t)
    t = 2*np.pi*np.arange(2*number)/(2*number)
    x, y = np.cos(t), .5*np.sin(t)
    dist = np.hypot(x[:, None]-sx, y[:, None]-sy)
    weights = np.linalg.lstsq(.25j*initial_hankel(k*dist),
                              -np.exp(1j*k*x), rcond=1e-13)[0]
    return sx, sy, weights


def verify():
    for parent in Path(__file__).resolve().parents:
        local = parent / ".publication" / "beam-validation-deps"
        if local.is_dir():
            sys.path.insert(0, str(local))
            break
    from flint import arb, acb, ctx
    ctx.prec = 80
    k = arb(6851763375)/10**9
    delta = arb(35)/10**9
    sx, sy, g = init(float(k))
    sx = [arb(float(value)) for value in sx]
    sy = [arb(float(value)) for value in sy]
    g = [acb(float(value.real), float(value.imag)) for value in g]
    A = sum(abs(value) for value in g)
    assert A < 65
    rho_sources = arb(71)/100
    aa = (3*rho_sources+1/rho_sources)/4
    bb = (3*rho_sources-1/rho_sources)/4
    assert all((x/aa)**2 + (y/bb)**2 < 1 for x,y in zip(sx,sy))
    assert 1-aa > arb(1)/10 and aa < 1
    half = arb(1)/2
    def H(z,n):
        return acb(z.bessel_j(n), z.bessel_y(n))
    assert abs(H(half,0))**2+abs(H(half,1))**2 < 4
    ngrid, n = 1024, 255
    e = arb(0)
    samples = []
    tick = perf_counter()
    for j in range(ngrid):
        angle = 2*arb.pi()*j/ngrid
        x, s = angle.cos(), angle.sin()
        residual = acb(0, k*x).exp()
        need_flux = 0 < j < ngrid//2 and j % 4 == 0
        q = acb(0, k*x/2)*residual
        for xx, yy, w in zip(sx,sy,g):
            dx, dy = x-xx, s/2-yy
            r = (dx*dx+dy*dy).sqrt()
            z = k*r
            residual += acb(0,half/2)*w*H(z,0)
            if need_flux:
                q -= acb(0,k/4)*w*H(z,1)*(dx*x/2+dy*s)/r
        e=e.max(abs(residual))
        if need_flux:
            samples.append(q)
    print("Dyadic weight l1",A.str(9),"1024-node residual", e.str(9),
          "seconds", round(perf_counter()-tick,1), flush=True)
    rho = arb(4)/5
    T = 2*10**11*rho**(n+1)/(1-rho)
    T1 = T*(n+1+rho/(1-rho))
    f0 = 3*e+4*T
    f1 = 3*n*(e+T)+T1
    # Uniform frequency extension. H0,H0' have modulus <2. r H0'' is
    # bounded by 2r+2/k via the Bessel equation. The two factors below are
    # bounds for derivatives of the residual or angular residual wrt k.
    f0 += delta*(1+A)
    f1 += delta*(8+8*A)
    dtn = (2*arb.pi()).sqrt()*((4+arb(2).sqrt())*2*f1+30*f0)
    # Symmetric angular window: first angular derivative integrates to zero.
    width=arb(1)/1024
    mean_error = dtn/(2*width).sqrt()+300000*width**2/6+delta*(8+8*A)
    print("Full band residual F0",f0.str(9),"Ftheta",f1.str(9),
          "normal-derivative L2",dtn.str(9),"window-mean error",
          mean_error.str(9),flush=True)
    assert mean_error < arb(".08")
    counts=[]
    for j in range(128):
        phase=(arb.pi()*j/128).union(arb.pi()*(j+1)/128)
        rot=acb(0,phase).exp()
        signs=[]
        for value in samples:
            z=(rot*value).real
            if z > mean_error: signs.append(1)
            if z < -mean_error: signs.append(-1)
        counts.append(sum(a != b for a,b in zip(signs,signs[1:])))
    print("Upper-wall strict sign reversals, min/max across 128 phase boxes",
          min(counts),max(counts))
    print("Upper-wall reversals on phase interval [0, pi/128]",counts[0])
    assert min(counts) >= 5 and counts[0] >= 6


if __name__ == "__main__":
    verify()
