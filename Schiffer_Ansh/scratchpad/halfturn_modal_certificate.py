"""3-D sound-soft interval proof for finite axial symmetry or weak first modes."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np

shared = next(p for p in Path(__file__).resolve().parents if (p / "recentered_certificate.py").exists())
sys.path.insert(0, str(shared))
from recentered_certificate import I, exact_interval, minabs, cylindrical_j_lower
from soft_enclosure_check import hankel_square, regular, sin_cos
from soft_sphere_outer import down, hankel_poly, norm_poly, sincos


MOMENT_TEST = "--moment-test" in sys.argv
A = F(59,25) if MOMENT_TEST else F(19,8)
START = F(63,16) if MOMENT_TEST else F(4)
CYLINDER_RADIUS = F(127,32) if MOMENT_TEST else F(4)
MEASURED_ERROR = F(1,2**16) if MOMENT_TEST else F(0)
L = 16
TAIL_ERROR = F(1, 2**24)
ETAS = [F(i, 4) for i in (11, 8, 16, 23, 7, 35, 48, 12, 20, 29, 6, 9, 13, 15, 18, 26, 40, 60, 80)]


@lru_cache(maxsize=None)
def weights(eta):
    sine, cosine = sin_cos(A)
    ms = [(cosine[0] / A, cosine[1] / A),
          (cosine[0] / A**2 + sine[0] / A, cosine[1] / A**2 + sine[1] / A)]
    for l in range(1, L):
        u, v = ms[-2:]
        ms.append(((2*l+1)*v[0]/A-u[1], (2*l+1)*v[1]/A-u[0]))
    assert ms[0][1] < 0 < ms[1][0]
    assert ms[2][0] > 2 * ms[1][1] / A and ms[3][0] > 3 * ms[2][1] / A
    intervals, upper = [], []
    for l in range(L):
        jl, ju = regular(l, A)
        ml, mu = ms[l]
        q0, q1 = ml/(ju if ml >= 0 else jl), mu/(jl if mu >= 0 else ju)
        assert jl > 0 and q0 + eta > 0
        low, high = (2*l+1)/(q1+eta), (2*l+1)/(q0+eta)
        intervals.append(exact_interval(low, high))
        upper.append(high)
    first_omitted = (2*L+1) * regular(L, A)[1] / ms[L][0]
    factor = 1 - A**2 / (2*(2*L+3))
    assert A**2 / ((2*L+1)*(L+1)*factor) < F(1, 2)
    assert 2 * A**2 * (1/START + F(1, 2*L+1))**2 / factor < F(127, 128)
    tail0 = 2 * first_omitted
    tail1 = 128 * first_omitted * hankel_square(L, START)
    assert (1 + eta**2) * tail0 * tail1 / 4 < TAIL_ERROR**2
    first = sum(upper) + tail0
    far = sum(w*hankel_square(l, F(14)) for l,w in enumerate(upper)) + tail1
    return intervals, exact_interval(first), exact_interval(tail1), (1+eta**2)*first*far


def could_be_outside(boxes):
    r = I(boxes[:, 0], boxes[:, 1])
    mu = I(boxes[:, 2], boxes[:, 3])
    z = r*mu
    rho_squared = (r*r)*(1.-mu*mu)
    return (z.h >= 6.9375) | (z.l <= -4.75) | (rho_squared.h >= float(CYLINDER_RADIUS**2))


def certify_boxes(boxes, eta):
    radius = I(boxes[:, 0], boxes[:, 1])
    mu = I(boxes[:, 2], boxes[:, 3])
    inv = 1 / radius
    t = exact_interval(eta)
    wl, first, second, _ = weights(eta)
    arg2 = (2 * mu * mu - 1).bounded(-1, 1)
    a0, a1 = I(0.), I(1.)
    b0, b1 = I(0.), I(1.)
    derivative = I(0.)
    sr, si = I(0.), I(0.)
    for l in range(L):
        hr, hi = hankel_poly(l, inv)
        sr += wl[l] * a1 * hr
        si += wl[l] * a1 * hi
        if "--halfturn-only" in sys.argv:
            factor = ((1 + b1)/2).bounded(0, 1)
        elif l:
            missing = 2*(1-mu*mu)*derivative*derivative/(l*(l+1))
            factor = (1-missing).bounded(0,1)
        else:
            factor = I(1.)
        second += wl[l] * norm_poly(l,inv) * inv * inv * factor
        derivative = (l+1)*a1 + mu*derivative
        a0, a1 = a1, (((2*l+1)*mu*a1-l*a0)/(l+1)).bounded(-1, 1)
        b0, b1 = b1, (((2*l+1)*arg2*b1-l*b0)/(l+1)).bounded(-1, 1)
    rad2 = (1+t*t)*first*second/4
    sn, cs = sincos(radius*(1-mu))
    re, im = cs - (sr+t*si)*inv/2, -sn + (t*sr-si)*inv/2
    lower = down(down(minabs(re)**2)+down(minabs(im)**2))
    ep = exact_interval(TAIL_ERROR + MEASURED_ERROR)
    return lower > (rad2+ep*(1+rad2)+ep*ep).h


def check():
    assert weights(F(11,4))[3] < 1
    assert cylindrical_j_lower(0, F(24,10)) > 0
    length = F(111,16) + F(19,4)
    assert (F(24,10)/CYLINDER_RADIUS)**2 + 9*F(31415,10000)**2/length**2 > 1
    if MOMENT_TEST:
        assert cylindrical_j_lower(1, F(383,100)) > 0
        assert (F(383,100)/CYLINDER_RADIUS)**2 + F(31415,10000)**2/length**2 > 1
    assert cylindrical_j_lower(2, F(4)) > 0
    rs, ms = np.arange(int(16*START),224)/16, np.arange(-128,128)/128
    left = np.stack(np.meshgrid(rs,ms,indexing='ij'),axis=-1).reshape((-1,2))
    boxes = np.column_stack([left[:,0],left[:,0]+1/16,left[:,1],left[:,1]+1/128])
    for level in range(14):
        boxes = boxes[could_be_outside(boxes)]
        count = len(boxes)
        for eta in ETAS:
            if not len(boxes):
                break
            boxes = boxes[~certify_boxes(boxes,eta)]
        print(f"{level}: tested {count}, remaining {len(boxes)}", flush=True)
        if not len(boxes):
            return
        for i in (0,2):
            mid = .5*(boxes[:,i]+boxes[:,i+1])
            upper = boxes.copy()
            boxes[:,i+1],upper[:,i] = mid,mid
            boxes = np.concatenate([boxes,upper])
    raise RuntimeError("Some boxes still allow a zero.")


if __name__ == "__main__":
    check()
