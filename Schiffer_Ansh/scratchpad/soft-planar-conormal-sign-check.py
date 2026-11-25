"""Rational bounds for six alternating conormal signs on a ka=2 soft disk."""

from fractions import Fraction as F
from math import factorial


class I:
    """Rational interval with outward rounding to a common denominator."""
    scale = 10**16

    def __init__(self, lo, hi=None):
        hi = lo if hi is None else hi
        self.lo = F((F(lo) * self.scale).__floor__(), self.scale)
        self.hi = F((F(hi) * self.scale).__ceil__(), self.scale)

    @staticmethod
    def wrap(x):
        return x if isinstance(x, I) else I(x)

    def __add__(self, x):
        x = self.wrap(x)
        return I(self.lo+x.lo, self.hi+x.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, x):
        return self + (-self.wrap(x))

    def __mul__(self, x):
        x = self.wrap(x)
        ends = [a*b for a in (self.lo, self.hi) for b in (x.lo, x.hi)]
        return I(min(ends), max(ends))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = self.wrap(x)
        assert x.lo*x.hi > 0
        return self * I(1/x.hi, 1/x.lo)


def alt_atan(q):
    terms = [F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(15)]
    one, two = sum(terms), sum(terms[:-1])
    return I(min(one, two), max(one, two))


pi = 16*alt_atan(5) - 4*alt_atan(239)
# Integral comparison gives H_N-log(N)-1/N < gamma < H_N-log(N).
log_two_lo = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(18))
log_two = I(log_two_lo, log_two_lo + F(3, 37*3**37))
harmonic = sum((I(F(1,j)) for j in range(1,1025)), I(0))
gamma = harmonic - 10*log_two + I(F(-1,1024), 0)


def alt_interval(terms):
    one, two = sum(terms), sum(terms[:-1])
    return I(min(one,two), max(one,two))


def bessel_j(n):
    return alt_interval([F((-1)**j,factorial(j)*factorial(n+j)) for j in range(15)])


def harmonic_sum(weight):
    h = F(0)
    terms = []
    for ell in range(1,16):
        h += F(1,ell)
        terms.append(F((-1)**(ell+1)*ell**weight,factorial(ell)**2)*h)
    return alt_interval(terms)


N = 10
js = [bessel_j(n) for n in range(N+1)]
ys = [(2*gamma*js[0] + 2*harmonic_sum(0))/pi,
      (2*gamma*js[1] - js[0] - 2*harmonic_sum(1))/pi]
for n in range(1,N):
    ys.append(n*ys[n]-ys[n-1])
# For n>=N the recurrence preserves negative sign and |Y_(n+1)| >= (n-1)|Y_n|.
assert ys[N].hi < ys[N-1].lo < 0 and ys[N-1].hi < 0
tail = F(2,1)/(-ys[N].hi)*F(N-1,N-2)


def projected_conormal(cos_theta):
    # Drop one angle-independent nonzero complex Wronskian constant. Test the
    # real part of sum (2-delta_n0)i^n cos(n theta)/H_n^(1)(2).
    tn_minus, tn = F(1), F(1)
    total = I(0)
    for n in range(N):
        if n == 1:
            tn = cos_theta
        elif n > 1:
            tn_minus, tn = tn, 2*cos_theta*tn-tn_minus
        j, y = js[n], ys[n]
        numerator = (j, y, -j, -y)[n % 4]
        total += (1 if n == 0 else 2)*tn*numerator/(j*j+y*y)
    return total + I(-tail,tail)


bounds = [projected_conormal(c) for c in (F(1), F(1,2), F(0), F(-1))]
assert bounds[0].lo > F(1,5) and bounds[1].hi < -F(1,2)
assert bounds[2].lo > F(19,10) and bounds[3].hi < -F(13,10)
for angle, val in zip(("0","pi/3","pi/2","pi"),bounds):
    print(angle, f"[{float(val.lo):.8f}, {float(val.hi):.8f}]")
