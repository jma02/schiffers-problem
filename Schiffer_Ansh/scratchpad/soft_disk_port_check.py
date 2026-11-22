"""Rationally certify ordered normal-current signs for two sound-soft disks."""

from fractions import Fraction as Q
from math import factorial


class I:
    """A rational interval with outward rounding to keep denominators short."""

    scale = 10**24

    def __init__(self, lo, hi=None):
        if isinstance(lo, I):
            self.lo, self.hi = lo.lo, lo.hi
            return
        hi = lo if hi is None else hi
        self.lo = Q(Q(lo) * self.scale // 1, self.scale)
        self.hi = -Q(-Q(hi) * self.scale // 1, self.scale)
        assert self.lo <= self.hi

    def __add__(self, other):
        other = I(other)
        return I(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -I(other)

    def __mul__(self, other):
        other = I(other)
        products = [x * y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return I(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = I(other)
        assert other.lo * other.hi > 0
        return self * I(1 / other.hi, 1 / other.lo)

    def square(self):
        return I(0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2),
                 max(self.lo**2, self.hi**2))


def log_real(value):
    t = (value - 1) / (value + 1)
    assert 0 < t < 1
    mid = 2 * sum(t**(2*n+1)/(2*n+1) for n in range(50))
    tail = 2*t**101/(101*(1-t*t))
    return I(mid, mid + tail)


def constants(x):
    log_two = log_real(Q(2))
    # log(1+1/j)-1/(j+1) is the integral of (1-t)/((j+t)(j+1))
    # for 0<t<1. Summing sandwiches H_n-log(n)-gamma between
    # 1/(2(n+1)) and 1/(2n) using lower integral comparison.
    harmonic = sum(Q(1, j) for j in range(1, 2049))
    gamma = I(harmonic - Q(1, 4096) - 11*log_two.hi,
              harmonic - Q(1, 4098) - 11*log_two.lo)

    def arctan_inverse(b):
        value = sum(Q((-1)**n, (2*n+1)*b**(2*n+1)) for n in range(20))
        return I(value, value + Q(1, 41*b**41))

    pi = 16 * arctan_inverse(5) - 4 * arctan_inverse(239)
    return pi, gamma + log_real(x/2)


def bessel_j(n, x):
    # At both tested arguments the tail after index 31 has decreasing terms.
    def magnitude(l):
        return (x/2)**(n+2*l) / (factorial(l)*factorial(n+l))
    value = sum((-1)**l * magnitude(l) for l in range(32))
    return I(value, value + magnitude(32))


def bessel_y(cutoff, js, x):
    pi, alpha = constants(x)
    harmonic, first_sum, second_sum = Q(0), Q(0), Q(0)
    for l in range(1, 32):
        harmonic += Q(1, l)
        term = (-(x/2)**2)**l * harmonic/factorial(l)**2
        first_sum += term
        second_sum += 2*l*term/x
    next_term = (x/2)**64/factorial(32)**2 * (harmonic + Q(1, 32))
    first_sum = I(first_sum, first_sum + next_term)
    second_sum = I(second_sum, second_sum + 64*next_term/x)
    ys = [2 * (alpha*js[0] - first_sum)/pi,
          2 * (alpha*js[1] - js[0]/x + second_sum)/pi]
    for n in range(1, cutoff + 1):
        ys.append(2*n/x * ys[-1] - ys[-2])
    return ys


def enclosures(x, nodes, imag_weight, cutoff):
    js = [bessel_j(n, x) for n in range(cutoff + 1)]
    ys = bessel_y(cutoff, js, x)
    assert ys[-1].hi < ys[-2].lo < 0
    assert 2*(cutoff+1)/x - 1 >= 2
    # At n>=cutoff+1, |Y_(n+1)| >= (2*n/x-1)|Y_n| >= 2|Y_n|.
    # Each omitted term is bounded by 2/|Y_n|, hence the tail by 4/|Y_(cutoff+1)|.
    tail = 4*(1+abs(imag_weight)) / (-ys[-1].hi)
    results = []
    for mu in nodes:
        total = I(-tail, tail)
        current, following = Q(1), mu
        for n, (j, y) in enumerate(zip(js, ys)):
            real, imag = (j, -y) if n % 2 == 0 else (y, j)
            numerator = (-1)**(n//2) * (real + imag_weight*imag)
            term = numerator / (j.square() + y.square())
            total += (1 if n == 0 else 2) * current * term
            current, following = following, 2*mu*following - current
        results.append(total)
    return results


if __name__ == "__main__":
    assert bessel_j(0, Q(4)).hi < 0
    first, middle, third = enclosures(Q(4), (Q(1, 2), Q(0), Q(-1, 2)), 0, 16)
    assert first.hi < -1 and middle.lo > 3 and third.hi < -1
    for angle, interval in zip(("pi/3", "pi/2", "2pi/3"), (first, middle, third)):
        print(f"{angle}: {float(interval.lo):.5f} to {float(interval.hi):.5f}")
    nodes = [Q(j, 100) for j in (100, 93, 75, 46, 11, -30, -73, -100)]
    results = enclosures(Q(27, 4), nodes, -10, 24)
    for n, (mu, interval) in enumerate(zip(nodes, results)):
        assert interval.hi < -1 if n % 2 == 0 else interval.lo > 1
        print(f"ka=27/4, cos(theta)={str(mu):>7}: "
              f"{float(interval.lo):.5f} to {float(interval.hi):.5f}")
    # The alternating J0 series at 12/5, truncated at the fifth term index.
    assert sum((-Q(36, 25))**n/factorial(n)**2 for n in range(6)) > 0
