"""Directed decimal bounds for the focal-segment test in thin-convex-soft-pressure-area.md."""

from decimal import Decimal, getcontext


getcontext().prec = 48


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = Decimal(lo)
        self.hi = Decimal(hi) if hi is not None else self.lo

    @staticmethod
    def outer(lo, hi):
        return Interval(lo.next_minus(), hi.next_plus())

    def __add__(self, other):
        other = box(other)
        return self.outer(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) - self

    def __mul__(self, other):
        other = box(other)
        values = [a * b for a in (self.lo, self.hi)
                  for b in (other.lo, other.hi)]
        return self.outer(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = box(other)
        assert other.lo * other.hi > 0
        return self * self.outer(1 / other.hi, 1 / other.lo)

    def __rtruediv__(self, other):
        return box(other) / self

    def monotone(self, function):
        return self.outer(function(self.lo), function(self.hi))

    def sqrt(self):
        return self.monotone(Decimal.sqrt)

    def exp(self):
        return self.monotone(Decimal.exp)

    def log(self):
        return self.monotone(Decimal.ln)

    def cosh(self):
        return (self.exp() + (-self).exp()) / 2

    def sinh(self):
        return (self.exp() - (-self).exp()) / 2


def box(value):
    return value if isinstance(value, Interval) else Interval(value)


def propagate(value, derivative, rate, step):
    c = (rate * step).cosh()
    s = (rate * step).sinh()
    return c * value + s / rate * derivative, rate * s * value + c * derivative


pi = Interval('3.14159265358979323846264338327950288',
              '3.14159265358979323846264338327950289')
mu = box(3).log()
steps = 16
step = mu / steps
standing, slope = box(0), box(1)
for i in range(1, steps + 1):
    ch = (i * step).cosh()
    rate = (36 - 9 * ch * ch).sqrt()
    standing, slope = propagate(standing, slope, rate, step)

R0, R1 = box('4.5'), box(7)
amplitude = (2 / (1 - box('40.25') / 49)).sqrt()
slope = box(2).sqrt()
step = (R1 - R0) / steps


def radial_coefficient(r, eigenvalue):
    square = r * r
    return 1 - (eigenvalue - box('4.75')) / square + 81 / (16 * square * square)


for i in range(1, steps + 1):
    low = R1 - i * step
    high = low + step
    qlo = radial_coefficient(low, 45)
    qhi = radial_coefficient(high, 36)
    rate = box(max(abs(qlo.lo), abs(qhi.hi))).sqrt()
    amplitude, slope = propagate(amplitude, slope, rate, step)

outgoing = amplitude / R0.sqrt()
measured = 2 * (2 * pi).sqrt() * standing / outgoing
pressure = box('2.5') * 4 * (box(41) / 40) * (box(41) / 40) * (pi / 2 + 75 * pi)
width = box('0.0001') / 3
factor = box(8).sqrt() * box(2).sqrt().sqrt()
meridian = factor * (width / 6).sqrt()
cosh = meridian.cosh()
tip = factor / box(6).sqrt() * (meridian * (46 + 9 * cosh * cosh).sqrt()).exp()
geometric = (32 * pi * width * (1 + 3 / width).log()
             + 32 * box(3).sqrt() * width * width / 6)
budget = tip * (pressure * geometric).sqrt()

print(f"Standing radial lower: {standing.lo:.9f}")
print(f"Outgoing radial upper: {outgoing.hi:.9f}")
print(f"Measured normalized pairing lower: {measured.lo:.9f}")
print(f"Rival normalized pairing upper: {budget.hi:.9f}")
assert measured.lo > 16 and budget.hi < Decimal('14.22')
