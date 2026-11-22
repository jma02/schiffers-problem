"""Certify nonvanishing of a soft disk's conormal when kR = 2*j_(1,1)."""

from fractions import Fraction as F
from pathlib import Path
import sys

import numpy as np

source = next(p for p in Path(__file__).resolve().parents
              if (p / 'winding_bessel.py').is_file())
sys.path.insert(0, str(source))
from winding_bessel import initial_pairs


class Interval:
    scale = 2**110

    def __init__(self, lo, hi=None):
        hi = lo if hi is None else hi
        self.lo = F((F(lo) * self.scale).__floor__(), self.scale)
        self.hi = F((F(hi) * self.scale).__ceil__(), self.scale)

    def __add__(self, v):
        return Interval(self.lo + v.lo, self.hi + v.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, v):
        return self + (-v)

    def __mul__(self, v):
        a = [s*t for s in (self.lo, self.hi) for t in (v.lo, v.hi)]
        return Interval(min(a), max(a))

    def __truediv__(self, v):
        assert v.lo * v.hi > 0
        return self * Interval(1 / v.hi, 1 / v.lo)

    def bound(self):
        return max(abs(self.lo), abs(self.hi))

    def mid(self):
        return float((self.lo + self.hi)/2)


# Dyadic arguments for the validated rational J_0,Y_0 and derivative series.
mid = F(round(7.663411940415025 * 2**42), 2**42)
eps = F(1, 2**38)
for sign in (-1, 1):
    (_, jp), _ = initial_pairs((mid + sign*eps)/2)
    # J_1=-J_0': it changes from positive to negative.
    assert (jp[1] < 0) if sign < 0 else (jp[0] > 0)
# Consecutive J1 zeros (including its regular origin) are > pi apart by
# Dirichlet comparison for sqrt(r) J1, with potential 3/(4r^2).
x = Interval(mid - eps, mid + eps)
((j0, jp), (y0, yp)) = initial_pairs(mid)
val = [Interval(*p) for p in (j0, jp, y0, yp)]
assert max(a.bound() for a in val) < 1
# The first-order system (f,f')'=(f',-f-f'/r) has infinity norm <=2
# on this interval. Gronwall bounds every initial component's change by 4 eps.
pad = Interval(-4*eps, 4*eps)
js = [val[0]+pad, -val[1]+pad]
ys = [val[2]+pad, -val[3]+pad]
N = 24
for m in range(1, N):
    mul = Interval(2*m) / x
    js.append(mul * js[-1] - js[-2])
    ys.append(mul * ys[-1] - ys[-2])
assert ys[N].hi < ys[N-1].lo and ys[N-1].hi < 0 and 2*N/x.hi-1 > 4
# Every later |Y_m| grows by a factor >4. No tail derivative is needed.
tail = 2 / (-ys[N].hi) * F(4, 3)
assert tail < F(1, 10**7)

real, imag = [], []
for m in range(N):
    j, y = js[m], ys[m]
    den = j*j + y*y
    factor = Interval(1 if m == 0 else 2)
    re, im = ((j,-y), (y,j), (-j,y), (-y,-j))[m % 4]
    real.append(factor*re/den)
    imag.append(factor*im/den)

def verify_half(coeffs):
    # For dyadic grid points x=cos(phi), evaluate T_m by its real recurrence.
    # Each residual rounding error is <1e-14 since the computed T_m are <2.
    # The error recurrence has Green factors U_l(x) of size <=l+1. Thus its
    # maximum accumulated error up to m=N is <N^2*1e-14.
    grid = np.arange(-65536, 65537, dtype=np.float64) / 65536
    Tprev, T = np.ones_like(grid), grid.copy()
    total = np.zeros_like(grid) + coeffs[0].mid()
    magnitude = sum(q.bound() for q in coeffs)
    assert magnitude < 200
    coefficient_error = sum(max(abs(F.from_float(q.mid())-q.lo),
                                abs(F.from_float(q.mid())-q.hi)) for q in coeffs)
    assert coefficient_error < F(1, 1000000)
    for m in range(1, N):
        assert np.max(np.abs(T)) < 2
        total += coeffs[m].mid() * T
        Tprev, T = T, 2*grid*T - Tprev
    # The observed partial sums, and therefore the actual ones, stay <400.
    # The total propagation, multiplication and summation error is <1e-8,
    # excluding coefficient_error. |T_m'| <= m^2 extends from the grid.
    lip = sum(m*m*q.bound() for m, q in enumerate(coeffs))
    assert lip < 1750
    assert magnitude * N*N * F(1, 10**14) + 1000*N*F(1, 2**52) < F(1, 10**8)
    margin = coefficient_error + F(1, 10**8) + lip/F(131072) + tail
    assert margin < F(14, 1000)
    return np.abs(total)


mx = np.maximum(verify_half(real), verify_half(imag))
assert np.min(mx) > .0641
print('Uniform conormal certificate: max(|Re S|, |Im S|) > .050 at kR=2*j_(1,1).')
