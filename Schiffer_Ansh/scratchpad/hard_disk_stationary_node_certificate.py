"""Certify absence of simultaneous U=U_theta=0 on frequency bands for a hard disk."""

from fractions import Fraction
import math
import sys

import numpy as np

from hard_shell_annulus_certificate import Box, PI, GAMMA


z = Fraction(1, 3)
log2_lo = 2*sum(z**(2*j+1)/(2*j+1) for j in range(26))
log2_hi = log2_lo+2*z**53/(53*(1-z*z))
LOG2 = Box(.693147180559944, .693147180559947)
assert Fraction(float(LOG2.lo)) < log2_lo < log2_hi < Fraction(float(LOG2.hi))


def magnitude(x):
    return np.maximum(abs(x.lo), abs(x.hi))


def bessel_at(radius, order):
    # Point radii throughout [1/4,16]. At q=101 even the derivative
    # of the harmonic-number series remainder is below 10^-100.
    assert np.all(radius.lo == radius.hi)
    assert np.min(radius.lo) >= .25 and np.max(radius.hi) <= 16
    assert 10000 * Fraction(8**202, math.factorial(101)**2) < Fraction(1, 10**100)
    x = radius / 2
    square = x.square()
    js = []
    lead = Box(1)
    for m in range(order + 2):
        term = lead
        total = term
        for q in range(1, 101):
            term = -term * square / (q*(m+q))
            total = total + term
        js.append(total.widen(1e-100))
        lead = lead * x / (m+1)
    _, exponents = np.frexp(radius.lo / 2)
    mantissa = x / Box(np.ldexp(np.ones_like(radius.lo), exponents))
    z = (mantissa-1)/(mantissa+1)
    term = z
    log = term
    for q in range(1, 26):
        term = term * z.square()
        log = log + term/(2*q+1)
    log = (2*log).widen(1e-25) + Box(exponents)*LOG2
    harmonic, term, corr, dcorr = Box(0), Box(1), Box(0), Box(0)
    for q in range(1, 101):
        term = -term*square/(q*q)
        harmonic = harmonic + Box(1)/q
        incr = -harmonic*term
        corr = corr + incr
        dcorr = dcorr + incr*(2*q)/radius
    ys = [(2/PI)*((log+GAMMA)*js[0]+corr.widen(1e-100)),
          -(2/PI)*(js[0]/radius-(log+GAMMA)*js[1]+dcorr.widen(1e-100))]
    for m in range(1, order+1):
        ys.append(2*m*ys[m]/radius-ys[m-1])
    return js, ys


def check_tail(maximum, order):
    # For x<b<m, a negative Y_m(b) with bY'_m(b)>0 stays negative
    # and xY'_m(x)>=bY'_m(b) by the logarithmic radial equation.
    b = Box(maximum)
    m = order+1
    _, ys = bessel_at(b, m)
    assert ys[m].hi < ys[m-1].lo < -1
    # For all l>=m at b, the recurrence gives |Y_(l+1)| >=
    # (2l/b-1)|Y_l|, and bY'_l >= (l-b)|Y_l|.
    first = Fraction(2*m)/(m-Fraction(maximum))/Fraction(float(-ys[m].hi))
    ratio = Fraction(m+1, m) / (Fraction(2*m)/Fraction(maximum)-1)
    assert first / (1-ratio) < Fraction(float(1e-12))


def radial_weights(low_r, high_r, order):
    center = (low_r+high_r)*.5
    # All parameter endpoints/midpoints are dyadic.
    r = Box(center)
    js, ys = bessel_at(r, order)
    delta = (Box(high_r)-Box(low_r))/(2*Box(low_r))
    data = []
    safe = np.ones(len(center), dtype=bool)
    for m in range(order+1):
        coefficient = Box(np.maximum(m, high_r))
        growth = coefficient * delta
        assert np.all(growth.hi < .8)
        parts = []
        for seq in [js, ys]:
            h = seq[m]
            t = m*h-r*seq[m+1]
            # In log radius, h'=t and t'=(m^2-r^2)h. Gronwall
            # in |h|+|t|/p gives the interval for the change in t.
            size = Box(magnitude(h))+Box(magnitude(t))/coefficient
            diff = Box(magnitude(Box(m*m)-Box(low_r,high_r).square()))
            correction = delta * diff * size / (1-growth)
            parts.append(t.widen(correction.hi))
        dj, dy = parts
        norm = dj.square()+dy.square()
        ok = norm.lo > 0
        safe &= ok
        norm = Box(np.where(ok, norm.lo, 1),np.where(ok,norm.hi,1))
        factor = Box(2 if m else 1)*2/PI
        re, im = factor*dj/norm, -factor*dy/norm
        forms = [(re,im),(-im,re),(-re,-im),(im,-re)]
        data.append(forms[(m+1)%4])
    return data, safe


def angular_weights(count, indices, quadrant, order):
    t = Box((indices+.5)/count)
    tt = t.square()
    c0, s0 = (1-tt)/(1+tt), 2*t/(1+tt)
    if quadrant:
        c0 = -c0
    c, s = Box(np.ones(len(indices))), Box(np.zeros(len(indices)))
    weights = []
    for m in range(order+1):
        h = Box(m)/count
        ec = h*Box(magnitude(s))+h.square()/2
        es = h*Box(magnitude(c))+h.square()/2
        weights.append((c.widen(ec.hi),-m*s.widen(es.hi)))
        c, s = c*c0-s*s0, s*c0+c*s0
    return weights


def certify(left, right, order):
    check_tail(right, order)
    worst, boxes = np.inf, 0
    for quadrant in range(2):
        nr, nt = 64, 32
        ir, it = np.meshgrid(np.arange(nr),np.arange(nt),indexing='ij')
        ir, it = ir.ravel(),it.ravel()
        while len(ir):
            assert nr <= 2**19
            xr, ri = np.unique(ir, return_inverse=True)
            xt, ti = np.unique(it, return_inverse=True)
            lo = left + (right-left)*xr/nr
            hi = left + (right-left)*(xr+1)/nr
            radial, usable = radial_weights(lo,hi,order)
            angular = angular_weights(nt,xt,quadrant,order)
            f = [[Box(0),Box(0)],[Box(0),Box(0)]]
            for m in range(order+1):
                for i in range(2):
                    for j in range(2):
                        f[i][j] = f[i][j]+radial[m][i][ri]*angular[m][j][ti]
            margin = sum(x.widen(1e-12).square() for part in f for x in part).lo
            passed = usable[ri] & (margin > 0)
            boxes += np.count_nonzero(passed)
            if np.any(passed):
                worst = min(worst,np.min(margin[passed]))
            ir, it = ir[~passed], it[~passed]
            ir = np.repeat(2*ir,4)+np.tile([0,0,1,1],len(ir))
            it = np.repeat(2*it,4)+np.tile([0,1,0,1],len(it))
            nr, nt = nr*2,nt*2
    return boxes, worst


if __name__ == '__main__':
    maximum = int(sys.argv[1]) if len(sys.argv)>1 else 8
    for low_r, high_r, order in [(.25,.5,20),(.5,1,22),(1,2,26),(2,4,32),
                                  (4,8,42),(8,16,64)]:
        if high_r <= maximum:
            boxes, margin = certify(low_r,high_r,order)
            print(f'{low_r:g} <= ka <= {high_r:g}: {boxes} boxes, least squared-sum bound {margin:.9g}',
                  flush=True)
