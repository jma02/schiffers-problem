"""Exact rational proof of the first eight terms of the B_8 intensity drop."""

from fractions import Fraction as F
from math import factorial


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = F(hi) if hi is not None else self.lo

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Interval(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, other):
        values = [x * y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(values), max(values))

    def __truediv__(self, other):
        assert other.lo * other.hi > 0
        return self * Interval(1 / other.hi, 1 / other.lo)


def trig(x, parity):
    total = sum((-1)**((i - parity) // 2) * x**i / factorial(i)
                for i in range(parity, 81, 2))
    error = abs(x)**81 / factorial(81)
    return Interval(total - error, total + error)


def bessel(x):
    sine, cosine, radius = trig(x, 1), trig(x, 0), Interval(x)
    j = [sine / radius]
    y = [(Interval(0) - cosine) / radius]
    j.append((j[0] - cosine) / radius)
    y.append((y[0] - sine) / radius)
    for l in range(1, 7):
        scale = Interval(2 * l + 1) / radius
        j.append(scale * j[-1] - j[-2])
        y.append(scale * y[-1] - y[-2])
    return j, y


def intensity_sum(radius):
    ja, ya = bessel(F(8))
    jr, yr = bessel(radius)
    total = Interval(0)
    for l in range(8):
        g = jr[l] * ya[l] - yr[l] * ja[l]
        denominator = (ja[l] * ja[l] + ya[l] * ya[l]) * jr[0] * jr[0]
        total += Interval(2 * l + 1) * g * g / denominator
    return total


drop = intensity_sum(F(7, 5)) - intensity_sum(F(141, 100))
assert 132_564_174 < drop.lo <= drop.hi < 132_564_175
print('First eight degrees: 132564174 < normalized mean drop < 132564175.')

# One raw degree-five coefficient, tested at radius 4/3.
ja, ya = bessel(F(8))
jr, yr = bessel(F(4, 3))
ell = 5
det = jr[ell] * ya[ell] - yr[ell] * ja[ell]
amplitude_squared = Interval(2 * ell + 1) * det * det / (
    ja[ell] * ja[ell] + ya[ell] * ya[ell])
assert amplitude_squared.lo > 10_000
assert trig(F(4, 3), 0).lo * 5 > trig(F(4, 3), 1).hi
print('Squared degree-five amplitude exceeds 10000. Candidate bound is 125.')
