"""Exact interval bounds for the equatorial hard-sphere one-wave certificate."""

from fractions import Fraction as F
from math import factorial, isqrt, prod


SCALE = 10**18


class I:
    def __init__(self, a, b=None):
        a, b = F(a), F(a if b is None else b)
        self.lo = F(int(a*SCALE // 1), SCALE)
        self.hi = F(-int(-b*SCALE // 1), SCALE)
        assert self.lo <= self.hi

    def __add__(self, other):
        other = interval(other)
        return I(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -interval(other)

    def __rsub__(self, other):
        return other + -self

    def __mul__(self, other):
        other = interval(other)
        ends = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return I(min(ends), max(ends))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.lo > 0
        return self * I(1/other.hi, 1/other.lo)

    def squared(self):
        lo = 0 if self.lo <= 0 <= self.hi else min(abs(self.lo), abs(self.hi))
        return I(lo*lo, self.mag()**2)

    def mag(self):
        return max(abs(self.lo), abs(self.hi))


def interval(v):
    return v if isinstance(v, I) else I(v)


def upper_sqrt(q):
    return F(isqrt(int(q*SCALE**2))+1, SCALE)


def odd(n):
    return prod(range(1, 2*n, 2))  # (2n-1)!!, including n=0


def trig(x, parity):
    terms = [(-1)**j*x**(2*j+parity)/factorial(2*j+parity) for j in range(12)]
    return I(sum(terms), sum(terms[:-1]))


def normalized_j(x, ell):
    term = val = F(1)
    for n in range(1, 10):
        term *= -x*x/(2*n*(2*ell+2*n+1))
        val += term
    return I(val, val-term)


def bounds(lo, hi, cutoff):
    z = I(lo, hi)
    powers = [I(lo**j, hi**j) for j in range(2*cutoff+2)]
    c = I(trig(hi, 0).lo, trig(lo, 0).hi)
    s = I(trig(lo, 1).lo, trig(hi, 1).hi)
    big_y = [c, c+z*s]
    for ell in range(1, cutoff+1):
        big_y.append(big_y[-1] - powers[2]*big_y[-2]/((2*ell-1)*(2*ell+1)))
    big_j = [I(normalized_j(hi, l).lo, normalized_j(lo, l).hi) for l in range(cutoff+2)]
    real, ratios = [], []
    outer = F(0)
    for ell in range(cutoff+1):
        ep = (2*ell+1)*big_y[ell+1]-ell*big_y[ell]
        jp = ell*big_j[ell]-powers[2]*big_j[ell+1]/(2*ell+3)
        ratio = powers[2*ell+1]*jp/(ep*odd(ell)*odd(ell+1))
        value = I(1)/(ep*odd(ell)*(1+ratio.squared()))
        real.append(value)
        ratios.append(ratio)
        diff = value - big_j[ell]/odd(ell+1)
        outer += (2*ell+1)*powers[ell].hi*upper_sqrt(diff.mag()**2+(value*ratio).mag()**2)

    # Twice the first tail majorant suffices: subsequent ratios are below 1/2.
    n = cutoff+1
    outer += F(20, odd(n))
    slope = 3*real[1].lo-F(4*(n+1)*(2*n+1), odd(n))
    for ell in range(2, cutoff+1):
        v = real[ell] if ell % 2 else real[ell]*ratios[ell]
        slope -= (2*ell+1)*ell*(ell+1)*powers[ell-1].hi*v.mag()/2
    delta = max([F(4, odd(n)*odd(n+1))] + [q.mag() for q in ratios])
    gamma = (real[0]/(F(5, 2)*real[2]*(6-powers[2]))).hi
    return outer, delta, gamma, 1-gamma-delta**2*(1+gamma), slope


if __name__ == "__main__":
    bins, cutoff = 256, 8
    rows = [bounds(F(i, bins), F(i+1, bins), cutoff) for i in range(bins)]
    outer, delta, gamma, rank, slope = zip(*rows)
    print(f"3D hard ball: {bins} closed rational bins cover 0 <= ka <= 1, "
          f"degrees 0..{cutoff} plus analytic tails")
    print(f"  exterior |s| <= {float(max(outer)):.8f}; "
          f"phase ratio <= {float(max(delta)):.8f}; monopole ratio <= {float(max(gamma)):.8f}")
    print(f"  equatorial rank margin >= {float(min(rank)):.8f}; "
          f"surface angular slope / (ka) >= {float(min(slope)):.8f}")
    assert max(outer) < 1 and min(rank) > 0 and min(slope) > 0
