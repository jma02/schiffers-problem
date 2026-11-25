"""Sharpen the near-shadow certificate by projecting on edges of the cell hull."""

import argparse
import importlib.util
import os
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np


source = next(p/"cubic-forward-shadow-nonzero.py" for p in Path(__file__).resolve().parents
              if (p/"cubic-forward-shadow-nonzero.py").is_file())
spec = importlib.util.spec_from_file_location("shadow",source)
shadow = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shadow)


def slice_hull_floor(previous, current):
    nodes = []
    for layer in (previous,current):
        for column in (layer[:-1],layer[1:]):
            nodes.extend((column,np.roll(column,-1,axis=-1)))
    avg = sum(nodes)
    direction = np.conj(avg)/np.maximum(abs(avg),1e-100)
    cheap = np.minimum.reduce([np.real(value*direction) for value in nodes])
    mask = cheap < 0.003
    if not np.any(mask):
        return np.min(cheap)
    points = np.stack([value[mask] for value in nodes])
    best = cheap[mask].copy()

    def test(candidate):
        normal = np.conj(candidate)/np.maximum(abs(candidate),1e-100)
        projection = np.real(points*normal)
        # Both choices of sign are legitimate unit-norm support functionals.
        np.maximum(best,projection.min(axis=0),out=best)
        np.maximum(best,-projection.max(axis=0),out=best)

    for i in range(8):
        test(points[i])
        for j in range(i):
            test(1j*(points[i]-points[j]))
    return min(0.003,np.min(best))


def hull_floor(previous, current):
    return min(slice_hull_floor(previous[j:j+65], current[j:j+65])
               for j in range(0, len(current)-1, 64))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--bands",nargs="+",type=float,default=[6.65,6.7,6.8,7])
    parser.add_argument("--angles",type=int,default=2048)
    parser.add_argument("--tol",type=float,default=.00002)
    args = parser.parse_args()
    assert args.angles>=512 and args.angles&(args.angles-1)==0
    coeff = shadow.co.extract()
    assert np.sum(abs(coeff)) < 60
    shadow.v.ctx.prec = 448
    anchor = shadow.v.hankel_sequence(16*shadow.arb("2.7"),100)
    shadow.cells = hull_floor
    lower = [shadow.check(a,b,coeff,anchor,args.angles,args.tol)
             for a,b in zip(args.bands,args.bands[1:])]
    print("certified lower bounds",lower)
    assert min(lower)>0
