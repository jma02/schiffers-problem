"""Evaluate a single fixed focused receiver for alternative individual plane incidences.

The reciprocal field only computes predictions. Each entry applies the same
fixed 96 angular weights to the original column of the indicated incidence.
"""
from pathlib import Path
import importlib.util
import os
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np

here = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ovals", here/"gaussian-beam-nested-ovals.py")
m = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = m
spec.loader.exec_module(m)


def fit_wall(curve, n, focus, omega, weights):
    p = curve.frame(m.directions(2*n))[0]
    src = curve.center+.9*(curve.frame(m.directions(n))[0]-curve.center)
    def kernel(z):
        x = 16*abs(z[:, None]-src)
        return .25*(1j*m.bessel_real("j0", x)-m.bessel_real("y0", x))
    y = m.beam(p, focus, 16, omega, weights)
    c = np.linalg.lstsq(kernel(p), y, rcond=2e-14)[0]
    p = curve.frame(m.directions(4*n)+.37/n)[0]
    err = np.sqrt(np.mean(abs(kernel(p)@c-m.beam(p,focus,16,omega,weights))**2))
    return src, c, err


def main():
    D,K=m.geometry(16)
    focus=D.f(np.exp(2.12j))
    omega,weights=m.beam_data(focus,0,36,96)
    dirs=np.exp(1j*m.directions(16384))
    n=int(sys.argv[1]) if len(sys.argv)>1 else 256
    vals=[]
    for curve in (D,K):
        src,c,err=fit_wall(curve,n,focus,omega,weights)
        a=np.concatenate([np.exp(16j*m.dot(src, ds[:,None]))@c for ds in np.array_split(dirs,32)])
        vals.append(a)
        print('wall',curve.center,'n',n,'sum',sum(abs(c)),'RMS',err,'horizontal',a[0],flush=True)
    a,b=vals
    for field,name in [(a,'outer magnitude'),(b,'inner magnitude'),(a-b,'gap')]:
        j=int(np.argmin(abs(field)))
        print(name,'min',abs(field[j]),'angle',2*np.pi*j/len(a),'complex',field[j],
              'max',max(abs(field)),flush=True)
    print('all-phase ceiling 3.433 surpassed on fraction',np.mean(abs(a)>3.433),flush=True)


if __name__=='__main__': main()
