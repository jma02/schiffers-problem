"""Rational certificate for the transverse marked contour on the radius-six disk."""

from fractions import Fraction as F
from math import factorial


class Interval:
    scale = 10**130

    def __init__(self, lo, hi=None):
        hi = lo if hi is None else hi
        self.lo = F((F(lo) * self.scale).__floor__(), self.scale)
        self.hi = F((F(hi) * self.scale).__ceil__(), self.scale)
        assert self.lo <= self.hi

    def __add__(self, other):
        other = as_interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-as_interval(other))

    def __mul__(self, other):
        other = as_interval(other)
        ends = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(ends), max(ends))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = as_interval(other)
        assert other.lo * other.hi > 0
        return self * Interval(1 / other.hi, 1 / other.lo)

    def magnitude(self):
        return max(abs(self.lo), abs(self.hi))


def as_interval(value):
    return value if isinstance(value, Interval) else Interval(value)


def alternating(terms):
    even, odd = sum(terms), sum(terms[:-1])
    return Interval(min(even, odd), max(even, odd))


def logarithm(integer):
    t = F(integer - 1, integer + 1)
    total = sum(2 * t ** (2 * i + 1) / (2 * i + 1) for i in range(32))
    return Interval(total, total + 2 * t**65 / (65 * (1 - t**2)))


def inv_atan(q):
    return alternating([F((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(16)])


pi = 16 * inv_atan(5) - 4 * inv_atan(239)
log2 = logarithm(2)
# Euler--Maclaurin with its first alternating error term.
h = sum(F(1, i) for i in range(1, 1025))
gamma = Interval(h - F(1, 2048)) - 10 * log2 + Interval(0, F(1, 12 * 1024**2))


def bessel_table(x, log_half, nmax):
    half = F(x, 2)
    square = half**2
    j = [
        alternating([
            (-1)**ell * half**n * square**ell / (factorial(ell) * factorial(n + ell))
            for ell in range(60)
        ])
        for n in range(nmax + 1)
    ]
    harmonic = F(0)
    series, differentiated = [], []
    for ell in range(1, 60):
        harmonic += F(1, ell)
        term = (-1)**(ell + 1) * harmonic * square**ell / factorial(ell)**2
        series.append(term)
        differentiated.append(2 * ell * term / x)
    factor = log_half + gamma
    y = [
        2 * (factor * j[0] + alternating(series)) / pi,
        2 * (factor * j[1] - j[0] / x - alternating(differentiated)) / pi,
    ]
    for n in range(1, nmax):
        y.append(F(2 * n, x) * y[n] - y[n - 1])
    return j, y


nmax = 48
j_a, y_a = bessel_table(6, logarithm(3), nmax)
j_r, y_r = bessel_table(1, -log2, nmax)
trace_upper = F(0)
marked_flux = Interval(0)
for n in range(nmax + 1):
    multiplicity = 1 if n == 0 else 2
    assert y_a[n].lo * y_a[n].hi > 0
    denominator_lower = min(abs(y_a[n].lo), abs(y_a[n].hi))
    trace_upper += multiplicity * (j_r[n] * y_a[n] - j_a[n] * y_r[n]).magnitude() / denominator_lower
    if n % 2 == 0:
        square_norm = j_a[n] * j_a[n] + y_a[n] * y_a[n]
        marked_flux += -2 * multiplicity * j_a[n] * y_a[n] / (pi * j_r[n] * square_norm)

for y in (y_r, y_a):
    assert y[nmax].hi < y[nmax - 1].lo < 0 and y[nmax - 1].hi < 0
# For large n, |Y_{n+1}(1)| <= 2n|Y_n(1)| and
# |Y_{n+1}(6)| >= (n/3-1)|Y_n(6)| by the large negative start above.
# The majorant (3^n/n!) |Y_n(1)/Y_n(6)| has ratio <= 2/5.
majorant = F(3**nmax, factorial(nmax)) * y_r[-1].magnitude() / (-y_a[-1].hi)
trace_upper += 2 * (F(2, 3) * majorant + 1)
# All remaining even marked fluxes have nonnegative real part.
assert j_r[0].lo > F(3, 4)
assert trace_upper < 48_000_000
assert marked_flux.lo > 880_000_000
exponent_upper = trace_upper / (j_r[0].lo**2 * marked_flux.lo)
assert exponent_upper < F(1, 10)
exponential_lower = 1 - exponent_upper + exponent_upper**2 / 2 - exponent_upper**3 / 6
assert exponential_lower > F(914, 1000)
print("trace upper", float(trace_upper), "marked flux lower", float(marked_flux.lo))
print("exponent upper", float(exponent_upper), "certified radial bound > 0.914")
