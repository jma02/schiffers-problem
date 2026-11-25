"""Critical values, physical-sheet access and triangle bounds, using only stdlib."""
from fractions import Fraction as F
from math import ceil, floor

SCALE = 10**20


class Interval:
    def __init__(self, lo=0, hi=None):
        if isinstance(lo, Interval):
            self.lo, self.hi = lo.lo, lo.hi
            return
        hi = lo if hi is None else hi
        self.lo = F(floor(F(lo)*SCALE), SCALE)
        self.hi = F(ceil(F(hi)*SCALE), SCALE)

    def __add__(self, other):
        x = Interval(other)
        return Interval(self.lo+x.lo, self.hi+x.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-Interval(other))

    def __mul__(self, other):
        x = Interval(other)
        p = [a*b for a in (self.lo, self.hi) for b in (x.lo, x.hi)]
        return Interval(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, other):
        x = Interval(other)
        assert x.lo*x.hi > 0
        return self*Interval(1/x.hi, 1/x.lo)

    def abs_upper(self):
        return max(self.hi, -self.lo)

    def abs_lower(self):
        return max(self.lo, -self.hi, 0)


def add(z, w):
    return z[0]+w[0], z[1]+w[1]


def scale(z, factor):
    return z[0]*factor, z[1]*factor


def sub(z, w):
    return add(z, scale(w, -1))


def mul(z, w):
    return z[0]*w[0]-z[1]*w[1], z[0]*w[1]+z[1]*w[0]


def sqnorm(z):
    return z[0]*z[0]+z[1]*z[1]


def inverse(z):
    return z[0]/sqnorm(z), -z[1]/sqnorm(z)


def upper_norm(z):
    return sum(q.abs_upper() for q in z)


def lower_norm(z):
    return max(q.abs_lower() for q in z)


def det(z, w):
    return z[0]*w[1]-z[1]*w[0]


def coefficient(length, theta):
    # Each scalar component has Taylor remainder <= |theta|^21/21!.
    assert abs(F(theta)) < 1
    unit = Interval(1), Interval(0)
    power = unit
    for j in range(1, 21):
        power = scale((-power[1], power[0]), F(theta)/j)
        unit = add(unit, power)
    error = Interval('-0.00000000000000000002', '0.00000000000000000002')
    return scale(add(unit, (error, error)), F(length))


a, b, c = [coefficient(*pair) for pair in
           [('.32', '.22'), ('.16', '.85'), ('.045', '-.41')]]
addresses = [('.67425549', '.07812340'), ('-.13517693', '-.55883019'),
             ('-.53182386', '.17121089'), ('-.00725471', '.30949591')]
outward = [(0, 1), (1, -1), (0, -1)]
radius = F('0.00000003')
values = []
for i, coords in enumerate(addresses):
    z = tuple(Interval(q) for q in coords)
    z2 = mul(z, z)
    polynomial = sub(sub(sub(scale(mul(z2, z2), 2), mul(a, z2)), scale(mul(b, z), 2)), scale(c, 3))
    derivative = sub(sub(scale(mul(z2, z), 8), scale(mul(a, z), 2)), scale(b, 2))
    remainder = (upper_norm(polynomial) + radius**2*upper_norm(sub(scale(z2, 12), a))
                 + radius**3*upper_norm(scale(z, 8)) + 2*radius**4)
    assert remainder < radius*lower_norm(derivative)
    z = tuple(Interval(F(q)-radius, F(q)+radius) for q in coords)
    u = inverse(z)
    p, q, r = mul(a, u), mul(b, mul(u, u)), mul(c, mul(mul(u, u), u))
    v = add(add(scale(z, 2), p), add(q, r))
    values.append(v)
    if i < 3:
        j, sign = outward[i]
        for term in (scale(z, 2), add(q, scale(r, 2)), r):
            assert (term[j]*sign).lo > F('.10')
    print(f'v{i+1}', [(float(x.lo), float(x.hi)) for x in v])

zero = Interval(), Interval()
twice_area = -det(sub(values[1], values[0]), sub(values[2], values[0]))
assert twice_area.lo > F('6.7292')
for i in range(3):
    v, w = values[i], values[(i+1) % 3]
    j, sign = outward[i]
    assert all(((v[j]-x[j])*sign).lo > 0 for x in values if x is not v)
    e = sub(w, v)
    assert det(e, sub(values[3], v)).hi < F('-1.75')
    signed_origin = -det(e, sub(zero, v))
    assert signed_origin.lo > 0 and (signed_origin*signed_origin).lo > F('.378')**2*sqnorm(e).hi
    assert sqnorm(e).hi < F('3.93751')**2
assert twice_area.lo/F('3.93751') > F('1.709')
assert sqnorm(sub(values[2], values[0])).lo > F('3.93749')**2
print('area > 3.3646; diameter > 3.93749; min width > 1.709; contains B(0,.378)')
