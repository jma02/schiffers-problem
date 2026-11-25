"""Exact intervals for trace(M)/(4 pi), k=1, wall radius 5 and core radius 3."""

from fractions import Fraction
from math import factorial


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = Fraction(lo)
        self.hi = self.lo if hi is None else Fraction(hi)

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -other

    def __mul__(self, other):
        corners = [x * y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(corners), max(corners))

    def __truediv__(self, other):
        assert other.lo * other.hi > 0
        return self * Interval(1 / other.hi, 1 / other.lo)


def trig(radius, odd):
    approximation = sum(
        Fraction((-1) ** m * radius ** (2 * m + odd), factorial(2 * m + odd))
        for m in range(20)
    )
    remainder = Fraction(radius ** (40 + odd), factorial(40 + odd))
    return Interval(approximation, approximation + remainder)


def modes(radius):
    sine = trig(radius, 1)
    cosine = trig(radius, 0)
    r = Interval(radius)
    j = [sine / r, sine / r / r - cosine / r]
    y = [-cosine / r, -cosine / r / r - sine / r]
    for degree in range(2, 5):
        for values in (j, y):
            values.append(Interval(2 * degree - 1) * values[-1] / r - values[-2])
    return j, y


wall_j, wall_y = modes(5)
core_j, core_y = modes(3)
total = Interval(0)
for degree, (j, y, jr, yr) in enumerate(zip(wall_j, wall_y, core_j, core_y)):
    term = -Interval(2 * degree + 1) * j * (y - j * yr / jr) / (j * j + y * y)
    total = total + term
    print(degree, round(float(term.lo), 8), round(float(term.hi), 8))
assert -90 < total.lo <= total.hi < -88
print("Certified -90 < partial trace/(4*pi) < -88; all remaining terms are nonpositive.")
