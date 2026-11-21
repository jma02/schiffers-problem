"""Verify the normal-trace winding of one planar Dirichlet scattering field.

The approximate field is a plane wave plus finite outgoing point sources.
Only the certificate uses interval arithmetic. The least-squares initializer
can produce different coefficients on another platform.
"""

import ctypes
import ctypes.util
import math
import sys
from pathlib import Path

import numpy as np

from winding_bessel import bessel


def down(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


class Interval:
    __array_priority__ = 100

    def __init__(self, low, high=None):
        self.low = np.asarray(low, dtype=float)
        self.high = self.low if high is None else np.asarray(high, dtype=float)

    def __add__(self, other):
        other = as_interval(other)
        return Interval(down(self.low + other.low), up(self.high + other.high))

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.high, -self.low)

    def __sub__(self, other):
        return self + (-as_interval(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = as_interval(other)
        products = [self.low * other.low, self.low * other.high,
                    self.high * other.low, self.high * other.high]
        return Interval(down(np.minimum.reduce(products)), up(np.maximum.reduce(products)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = as_interval(other)
        assert np.all(other.low * other.high > 0)
        return self * Interval(down(1 / other.high), up(1 / other.low))

    def __getitem__(self, item):
        return Interval(self.low[item], self.high[item])

    def square(self):
        lower = np.where(self.low > 0, self.low,
                         np.where(self.high < 0, -self.high, 0))
        upper = np.maximum(abs(self.low), abs(self.high))
        return Interval(np.maximum(0, down(lower * lower)), up(upper * upper))

    def sqrt(self):
        assert np.all(self.low >= 0)
        return Interval(down(np.sqrt(self.low)), up(np.sqrt(self.high)))

    def magnitude(self):
        return np.maximum(abs(self.low), abs(self.high))

    def sum_rows(self):
        # Even serial summation of n binary64 endpoints has error bounded by
        # gamma_n sum(abs(values)). Factor four also covers rounding that sum.
        n = self.low.shape[1]
        error = up(4 * n * 2**-52 * self.magnitude().sum(axis=1))
        return Interval(down(self.low.sum(axis=1) - error),
                        up(self.high.sum(axis=1) + error))


def as_interval(x):
    return x if isinstance(x, Interval) else Interval(x)


class Box:
    def __init__(self, re, im):
        self.re, self.im = as_interval(re), as_interval(im)

    def __add__(self, other):
        return Box(self.re + other.re, self.im + other.im)

    def __mul__(self, other):
        if isinstance(other, Box):
            return Box(self.re * other.re - self.im * other.im,
                       self.re * other.im + self.im * other.re)
        return Box(self.re * other, self.im * other)

    def __sub__(self, other):
        return self + other * -1

    def sum_rows(self):
        return Box(self.re.sum_rows(), self.im.sum_rows())

    def max_l1(self):
        return float(np.max(up(self.re.magnitude() + self.im.magnitude())))


def cis(t):
    """Taylor at t/32, then five squarings. All calls have |t|/32 <= 0.80."""
    t = as_interval(t) / 32
    assert np.all(t.magnitude() < 0.8)
    square = t.square()
    re, im = Interval(1), Interval(1)
    term_re, term_im = Interval(1), Interval(1)
    for m in range(1, 12):
        term_re = -term_re * square / ((2*m) * (2*m-1))
        term_im = -term_im * square / ((2*m) * (2*m+1))
        re, im = re + term_re, im + term_im
    # Alternating remainders bounded by 1/24! < 2e-24.
    padding = Interval(-2e-24, 2e-24)
    z = Box(re + padding, t * (im + padding))
    for _ in range(5):
        z = Box(z.re.square() - z.im.square(), z.re * z.im * 2)
    return z


def curve(t):
    # z = exp(it) + (7/40)(exp(4it)+exp(-2it)).
    a = Interval(7) / 40
    z1, z4, zm = cis(t), cis(4*t), cis(-2*t)
    point = z1 + (z4 + zm) * a
    v = z1 + (z4*4 - zm*2) * a
    velocity = Box(-v.im, v.re)
    acceleration = (z1 + (z4*16 + zm*4)*a)*-1
    return point, velocity, acceleration


def initializer():
    lib = ctypes.CDLL("msvcrt" if sys.platform == "win32" else ctypes.util.find_library("m"))
    def hankel_part(name):
        f = getattr(lib, ("_" if sys.platform == "win32" else "") + name)
        f.argtypes = [ctypes.c_double]
        f.restype = ctypes.c_double
        return np.vectorize(f, otypes=[float])
    j0, y0 = hankel_part("j0"), hankel_part("y0")
    size = 200
    t = 2*np.pi*np.arange(size)/size
    def z(t):
        return np.exp(1j*t)*(1+0.35*np.cos(3*t))
    a = z(t+0.15j)
    p = z(2*np.pi*np.arange(2*size)/(2*size))
    r = 6*np.abs(p[:, None]-a)
    incident = np.exp(6j*(p*(21-20j)/29).real)
    c = np.linalg.lstsq(j0(r)+1j*y0(r), -incident, rcond=1e-14)[0]
    return a, c


def dot(px, py, vx, vy):
    return px * vx + py * vy


def enclosure(t, sources, coeffs):
    p, v, v2 = curve(t)
    nx, ny = v.im, -v.re
    gx, gy = p.re[:, None] - sources.real, p.im[:, None] - sources.imag
    r = (gx.square() + gy.square()).sqrt()
    rp = dot(gx, gy, v.re[:, None], v.im[:, None]) / r
    rpp = ((v.re.square() + v.im.square())[:, None]
           + dot(gx, gy, v2.re[:, None], v2.im[:, None]) - rp.square()) / r
    rn = dot(gx, gy, nx[:, None], ny[:, None]) / r
    arg = 6*r
    parts = bessel(arg.low, arg.high)
    j0, y0, j1, y1 = [Interval(*pair) for pair in parts]
    weights = Box(coeffs.real, coeffs.imag)
    h0, h1 = Box(j0, y0)*weights, Box(j1, y1)*weights
    dx, dy = Interval(21)/29, Interval(20)/29
    incident = cis(6*dot(p.re, p.im, dx, dy))
    inc_der = 6*dot(v.re, v.im, dx, dy)
    inc_der2 = 6*dot(v2.re, v2.im, dx, dy)
    ig = Box(-incident.im, incident.re)
    f0 = incident + h0.sum_rows()
    f1 = ig*inc_der - (h1*(6*rp)).sum_rows()
    f2 = ig*inc_der2 - incident*inc_der.square()
    f2 = f2 + (h1*(6*(rp.square()/r-rpp)) - h0*(36*rp.square())).sum_rows()
    flux = ig*(6*dot(nx, ny, dx, dy)) - (h1*(6*rn)).sum_rows()
    return (f0.max_l1(), f1.max_l1(), f2.max_l1()), flux, np.min(r.low)


def main():
    if len(sys.argv) > 1:
        sources, coefficients = np.load(Path(sys.argv[1]))
    else:
        sources, coefficients = initializer()
    weight_sum = (np.abs(coefficients.real) + np.abs(coefficients.imag)).sum()
    assert len(sources) <= 201 and weight_sum < 9999
    assert np.max(abs(sources.real) + abs(sources.imag)) < 2
    # Check each dyadic source is physically inside the radial wall. Avoid
    # atan2 and cos(3 theta) by using Re(source^3)/|source|^3.
    x, y = Interval(sources.real), Interval(sources.imag)
    r = (x.square() + y.square()).sqrt()
    angular = x * (x.square()-3*y.square())/(r*r*r)
    assert np.all((1+Interval(7)/20*angular-r).low > 0)
    sample_count, degree = 16384, 3072
    pi = Interval(down(math.pi), up(math.pi))
    sup = np.zeros(3)
    distances = []
    components = [[] for _ in range(4)]
    for start in range(0, sample_count, 128):
        index = np.arange(start, start+128)
        t = pi * (2*index) / sample_count
        residual, q, distance = enclosure(t, sources, coefficients)
        sup = np.maximum(sup, residual)
        distances.append(distance)
        for output, column in zip(components, (q.re.low, q.re.high, q.im.low, q.im.high)):
            output.append(column)
    assert min(distances) > .112
    # Every true real wall point is within 2.05*pi/M of its sampled point.
    # Thus distance to every source > .11. See boundary-winding.md for the
    # analytic strip estimate and the 1e-9 upper bound on truncation tails.
    factor = 2.45  # > 1/(1-pi*degree/sample_count)
    f = up((sup + 1e-9)*factor + 1e-9)
    error = up(2.06 * (15000*f[0] + 3600*f[1] + 3.1*f[2]))
    lo_x, hi_x, lo_y, hi_y = [np.concatenate(bucket) for bucket in components]
    qx, qy = Interval(lo_x, hi_x), Interval(lo_y, hi_y)
    def second(a):
        prev = Interval(np.roll(a.low, 1), np.roll(a.high, 1))
        nxt = Interval(np.roll(a.low, -1), np.roll(a.high, -1))
        return prev - 2*a + nxt
    delta2 = float(np.max(up(second(qx).magnitude()+second(qy).magnitude())))
    # Distance of the trace from its chord <= h² sup |Q''|/8. Fourier
    # truncation, sample second differences and Bernstein give the bound
    # below, in which .29 < 1-pi*N/M-(2*pi*N/M)^2/12.
    chord_error = up((delta2 + 4e-9)/(8*.29) + 2e-9)
    pad = error + chord_error + 1e-10
    rx = np.minimum(lo_x, np.roll(lo_x,-1))
    lx = np.maximum(hi_x, np.roll(hi_x,-1))
    ry = np.minimum(lo_y, np.roll(lo_y,-1))
    ly = np.maximum(hi_y, np.roll(hi_y,-1))
    margin = np.maximum.reduce([rx,-lx,ry,-ly])
    assert np.all(margin > pad), (margin.min(), pad)
    mid_y = (lo_y+hi_y)/2
    next_y = np.roll(mid_y, -1)
    up_cross = (mid_y<=0) & (next_y>0) & (rx>0)
    down_cross = (mid_y>0) & (next_y<=0) & (rx>0)
    winding = int(up_cross.sum()-down_cross.sum())
    print("Angular residual bounds", f)
    print("Unnormalized normal error", error, "chord error", chord_error)
    print("Smallest separating margin", margin.min(), "winding", winding)
    assert winding == -1


if __name__ == "__main__":
    main()
