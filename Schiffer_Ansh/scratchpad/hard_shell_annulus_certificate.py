"""Outward interval certificate for the hard disk ka=2, concentric core kb=1."""

import math
from fractions import Fraction as Q

import numpy as np


def lower(value):
    return np.nextafter(value, -np.inf)


def upper(value):
    return np.nextafter(value, np.inf)


class Box:
    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, dtype=np.float64)
        self.hi = self.lo if hi is None else np.asarray(hi, dtype=np.float64)

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        other = box(other)
        return Box(lower(self.lo + other.lo), upper(self.hi + other.hi))

    __radd__ = __add__

    def __sub__(self, other):
        return self + -box(other)

    def __rsub__(self, other):
        return box(other) + -self

    def __mul__(self, other):
        other = box(other)
        a, b = self.lo * other.lo, self.lo * other.hi
        c, d = self.hi * other.lo, self.hi * other.hi
        return Box(lower(np.minimum(np.minimum(a, b), np.minimum(c, d))),
                   upper(np.maximum(np.maximum(a, b), np.maximum(c, d))))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = box(other)
        assert np.all((other.lo > 0) | (other.hi < 0))
        return self * Box(lower(1 / other.hi), upper(1 / other.lo))

    def __rtruediv__(self, other):
        return box(other) / self

    def square(self):
        hi = upper(np.maximum(self.lo * self.lo, self.hi * self.hi))
        lo = np.where((self.lo <= 0) & (self.hi >= 0), 0,
                      lower(np.minimum(self.lo * self.lo, self.hi * self.hi)))
        return Box(lo, hi)

    def widen(self, error):
        return Box(lower(self.lo - error), upper(self.hi + error))

    def __getitem__(self, indices):
        return Box(self.lo[indices], self.hi[indices])


def box(value):
    return value if isinstance(value, Box) else Box(value)


def constants():
    def atan_bounds(x):
        partial = sum((-1)**q * x**(2*q + 1) / (2*q + 1) for q in range(21))
        return partial - x**43 / 43, partial

    a, b = atan_bounds(Q(1, 5))
    c, d = atan_bounds(Q(1, 239))
    pi_lo, pi_hi = 16*a - 4*d, 16*b - 4*c
    v = Q(1, 3)
    log2_lo = 2 * sum(v**(2*q + 1)/(2*q + 1) for q in range(26))
    log2_hi = log2_lo + 2*v**53/(53*(1-v*v))
    n = 128
    harmonic = sum(Q(1, q) for q in range(1, n + 1))
    offset = harmonic - Q(1, 2*n) + Q(1, 12*n*n) - Q(1, 120*n**4)
    gamma_lo = offset - 7*log2_hi
    gamma_hi = offset - 7*log2_lo + Q(1, 252*n**6)
    pi = Box(3.14159265358, 3.14159265360)
    gamma = Box(0.57721566489, 0.57721566492)
    assert Q(float(pi.lo)) < pi_lo < pi_hi < Q(float(pi.hi))
    assert Q(float(gamma.lo)) < gamma_lo < gamma_hi < Q(float(gamma.hi))
    return pi, gamma


PI, GAMMA = constants()
ORDER = 24
TAIL = 1e-12
COEFFICIENTS = [7940, 10690, -224, -3470, -4550, -7840, 7640, 3560, 3010, 599, -3370]


def bessel(r):
    # Here 1 <= r <= 2. Uniform remainders after 22 terms are below 10^-37.
    x = r / 2
    x2 = x.square()
    js = []
    lead = Box(1)
    for m in range(ORDER + 2):
        term = lead
        total = term
        for q in range(1, 23):
            term = -term * x2 / (q * (m + q))
            total = total + term
        js.append(total.widen(1e-37))
        lead = lead * x / (m + 1)
    z = (x-1)/(x+1)
    z2 = z.square()
    term = z
    log = term
    for q in range(1, 26):
        term = term * z2
        log = log + term / (2*q + 1)
    log = (2*log).widen(1e-25)
    harmonic = Box(0)
    term, correction, correction_der = Box(1), Box(0), Box(0)
    for q in range(1, 23):
        term = -term * x2 / (q*q)
        harmonic = harmonic + Box(1)/q
        increment = -harmonic * term
        correction = correction + increment
        correction_der = correction_der + increment * (2*q) / r
    ys = [(2 / PI) * ((log + GAMMA) * js[0] + correction.widen(1e-37)),
          -(2 / PI) * (js[0] / r - (log + GAMMA)*js[1] + correction_der.widen(1e-37))]
    for m in range(1, ORDER + 1):
        ys.append((2*m/r)*ys[m] - ys[m-1])
    return js, ys


def boundary():
    js, ys = bessel(Box(2))
    assert float(ys[4].hi) < float(ys[3].lo) < -1
    m = ORDER + 1
    assert Q(4*m*2**m, math.factorial(m-2)) / (1-Q(2*(m+1), m*(m-1))) < Q(TAIL)
    weights = []
    for m in range(ORDER + 1):
        dj = Box(m)/2 * js[m] - js[m+1]
        dy = Box(m)/2 * ys[m] - ys[m+1]
        den = dj.square() + dy.square()
        factor = (1 if m == 0 else 2) * (1 if (m // 2) % 2 == 0 else -1)
        # i/(dj+i dy), then multiply by i^m and the cosine multiplicity.
        real, imag = dy / den * factor, dj / den * factor
        if m % 2:
            real, imag = -imag, real
        weights.append((dj, dy, real, imag))
    return weights


WALL = boundary()


def radial_boxes(r):
    js, ys = bessel(r)
    modes = []
    for m, (dj, dy, re, im) in enumerate(WALL):
        val = js[m]*dy - ys[m]*dj
        der = (Box(m)/r) * val - (js[m+1]*dy - ys[m+1]*dj)
        tangent = -m * val / r
        modes.append((val*re, val*im, der*re, der*im, tangent*re, tangent*im))
    return modes


def angular_boxes(indices, count, quadrant):
    # t=tan(theta/2) on the first quadrant, theta -> pi-theta on the second.
    # Cell midpoint and radius in t are dyadic. |theta-theta_mid| <= 1/count.
    t = Box((indices + 0.5) / count)
    tt = t.square()
    base_cos = (1-tt)/(1+tt)
    if quadrant:
        base_cos = -base_cos
    base_sin = 2*t/(1+tt)
    co, si = Box(np.ones(len(indices))), Box(np.zeros(len(indices)))
    enclosing = []
    for m in range(ORDER + 1):
        h = Box(m) / count
        cos_error = h * Box(np.maximum(abs(si.lo), abs(si.hi))) + h.square()/2
        sin_error = h * Box(np.maximum(abs(co.lo), abs(co.hi))) + h.square()/2
        enclosing.append((co.widen(cos_error.hi), si.widen(sin_error.hi)))
        co, si = co * base_cos - si * base_sin, si * base_cos + co * base_sin
    return enclosing


def margin(ir, it, nr, nt, quadrant):
    ur, rr = np.unique(ir, return_inverse=True)
    ut, rt = np.unique(it, return_inverse=True)
    r = Box(1 + ur/nr, 1 + (ur+1)/nr)
    radial = radial_boxes(r)
    angles = angular_boxes(ut, nt, quadrant)
    components = [Box(0) for _ in range(6)]
    for m in range(ORDER + 1):
        co, si = angles[m]
        co, si = co[rt], si[rt]
        for i, coeff in enumerate(radial[m]):
            components[i] = components[i] + coeff[rr] * (co if i < 4 else si)
    u, v, us, vs, utau, vtau = [value.widen(TAIL) for value in components]
    g = [u, v, us.square()+utau.square()-u.square(), us*vs+utau*vtau-u*v,
         vs.square()+vtau.square()-v.square()]
    co, si = (value[rt] for value in angles[1])
    co2, si2 = (value[rt] for value in angles[2])
    r = r[rr]
    pairs = [(co*fr-si*ft-r*co*f, 2*r*fr-r.square()*f,
              2*r*(co2*fr-si2*ft)-r.square()*co2*f)
             for f, fr, ft in [(u, us, utau), (v, vs, vtau)]]
    for real, imag in zip(*pairs):
        g.extend([real, imag])
    result = sum((Box(c)/1000)*term for c, term in zip(COEFFICIENTS, g))
    return result.hi


def certify():
    worst = -np.inf
    total = 0
    for quadrant in range(2):
        nr, nt = 8, 16
        ir, it = np.meshgrid(np.arange(nr), np.arange(nt), indexing="ij")
        ir, it = ir.ravel(), it.ravel()
        while len(ir):
            assert nr <= 32768
            values = margin(ir, it, nr, nt, quadrant)
            assert np.all(np.isfinite(values))
            passed = values < 0
            total += int(np.count_nonzero(passed))
            if np.any(passed):
                worst = max(worst, np.max(values[passed]))
            ir, it = ir[~passed], it[~passed]
            ir = np.repeat(2*ir, 4) + np.tile([0, 0, 1, 1], len(ir))
            it = np.repeat(2*it, 4) + np.tile([0, 1, 0, 1], len(it))
            nr, nt = 2*nr, 2*nt
    print(f"{total} certified polar boxes; maximum upper bound {worst:.12g}")


if __name__ == "__main__":
    certify()
