"""Rational interval certificate for the circle trace symbol at j_{1,2}."""

from fractions import Fraction
from math import ceil, floor


SCALE = 10**72


class Interval:
    def __init__(self, lo, hi=None):
        if isinstance(lo, Interval):
            self.lo, self.hi = lo.lo, lo.hi
            return
        hi = lo if hi is None else hi
        self.lo = Fraction(floor(Fraction(lo) * SCALE), SCALE)
        self.hi = Fraction(ceil(Fraction(hi) * SCALE), SCALE)
        assert self.lo <= self.hi

    def __add__(self, other):
        other = Interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-Interval(other))

    def __rsub__(self, other):
        return Interval(other) - self

    def __mul__(self, other):
        other = Interval(other)
        values = [s * t for s in (self.lo, self.hi) for t in (other.lo, other.hi)]
        return Interval(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = Interval(other)
        assert other.lo * other.hi > 0
        return self * Interval(1 / other.hi, 1 / other.lo)

    def __rtruediv__(self, other):
        return Interval(other) / self


def absolute_upper(x):
    return max(abs(x.lo), abs(x.hi))


def initial_data(x):
    """J0, J1 and the nonlogarithmic parts of (pi/2)Y0, (pi/2)Y1."""
    u = -x * x / 4
    term = value = Interval(1)
    derivative = regular = regular_derivative = Interval(0)
    harmonic = Fraction(0)
    for k in range(1, 75):
        harmonic += Fraction(1, k)
        term = term * u / (k * k)
        value += term
        derivative += k * term
        regular -= harmonic * term
        regular_derivative += k * harmonic * term
    # Each omitted coefficient is bounded by k^2 times |term_k|.
    # For k>=75 the ratio of these majorants is |u|/k^2.
    assert absolute_upper(u) / 75**2 < Fraction(1, 2)
    remainder = 2 * 75**2 * absolute_upper(term * u / 75**2)
    error = Interval(-remainder, remainder)
    j0 = value + error
    j1 = -2 * (derivative + error) / x
    h0 = regular + error
    h1 = (-j0 + 2 * (regular_derivative + error)) / x
    return j0, j1, h0, h1


def root_box(prefix, left_sign):
    low = Fraction(prefix)
    high = low + Fraction(1, 10 ** len(prefix.split(".")[1]))
    assert (left_sign * initial_data(Interval(low))[1]).lo > 0
    assert (-left_sign * initial_data(Interval(high))[1]).lo > 0
    return Interval(low, high)


def log_ratio(b, z):
    w = (b - z) / (b + z)
    assert 0 < w.lo <= w.hi < Fraction(1, 3)
    term = w
    total = Interval(0)
    for k in range(74):
        total += 2 * term / (2 * k + 1)
        term = term * w * w
    return total + Interval(0, 3 * term.hi)


def cylinder_sequences(x, logarithm):
    j0, j1, h0, h1 = initial_data(x)
    j = [j0, j1]
    h = [h0 + logarithm * j0, h1 + logarithm * j1]
    for n in range(1, 14):
        j.append(2 * n * j[n] / x - j[n - 1])
        h.append(2 * n * h[n] / x - h[n - 1])
    return j, h


def certify():
    z = root_box("3.83170597020751231561443588630816076656454527428780", 1)
    b = root_box("7.01558666981561875353704998147652474327631150291131", -1)
    jz, hz = cylinder_sequences(z, 0)
    jb, hb = cylinder_sequences(b, log_ratio(b, z))
    symbol = {
        n: jb[n] / (jz[n] * (jz[n] * hb[n] - hz[n] * jb[n]))
        for n in range(2, 14)
    }
    for n in range(3, 13):
        second = symbol[n - 1] + symbol[n + 1] - 2 * symbol[n]
        assert second.hi < Fraction(-1, 50)
    # H = (pi/2)Y - (gamma+log(z/2))J at both arguments.
    # These checks seed its positive decreasing, convex ratio at z.
    ratio_z = {n: z * hz[n - 1] / hz[n] for n in (10, 11, 12)}
    assert (ratio_z[10] + ratio_z[12] - 2 * ratio_z[11]).lo > 0
    assert (ratio_z[11] - ratio_z[12]).lo > 0
    assert 0 < ratio_z[12].lo < ratio_z[12].hi < 2
    ratio_b = b * hb[11] / hb[12]
    assert 0 < ratio_b.lo < ratio_b.hi < 5
    reflection = jz[12] * hb[12] / (hz[12] * jb[12])
    assert 0 < reflection.lo < reflection.hi < Fraction(3, 10**6)
    print("Certified the second differences for n=3,...,12 and the tail seeds.")


if __name__ == "__main__":
    certify()
