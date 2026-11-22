"""Single-wave raw and boundary-corrected optical Grams on concentric balls."""
import math
import os
from pathlib import Path
import sys
import numpy as np

here = Path(__file__).resolve().parent
scr = next(p for p in (here,*here.parents) if (p/"gaussian-beam-nested-ovals.py").is_file())
sys.path.insert(0,os.environ.get("SCHIFFER_FLINT",str(scr.parent/".publication/beam-validation-deps")))
from flint import arb, ctx

ctx.prec = 192


def channels(radius, count):
    x = arb(str(radius))
    scale = (arb.pi()/(2*x)).sqrt()
    angles = []
    for ell in range(count):
        nu = arb(ell) + arb(1)/2
        j = float(scale*x.bessel_j(nu))
        y = float(scale*x.bessel_y(nu))
        s = -(1j**(ell+1))*math.sqrt(4*math.pi*(2*ell+1))/(j+1j*y)
        angles.append((j,y,np.array([s.real,s.imag])))
    return angles


def result(a, b, count):
    raw = np.zeros((2,2)); boundary = raw.copy()
    for (ja,ya,v),(jb,yb,w) in zip(channels(a,count),channels(b,count)):
        raw += -ja*ya*np.outer(v,v)-jb*yb*np.outer(w,w)
        raw += jb*ya*(np.outer(v,w)+np.outer(w,v))
        c = ja*v-jb*w
        boundary -= ya/ja*np.outer(c,c)
    return np.linalg.eigvalsh(raw),np.linalg.eigvalsh(raw-boundary)


if __name__ == "__main__":
    for a in (1.5,1.8,2,2.3,2.6,2.9,3.1,3.5,4.4,4.6):
        for b in (.2,.8,1.3):
            raw, corrected = result(a,b,22)
            print(f"{a:3.1f} {b:3.1f} raw {raw} corrected {corrected}")
