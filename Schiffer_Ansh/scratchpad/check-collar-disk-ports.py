"""Integer interval certificate for real pressure ports at every disk doublet ka <= 10."""

from fractions import Fraction

SCALE = 10**40


def ceil_div(p, q):
    return -((-p) // q)


class Interval:
    def __init__(self, x=0, *, raw=None):
        if raw is None:
            x = Fraction(x) * SCALE
            self.lo = x.numerator // x.denominator
            self.hi = ceil_div(x.numerator, x.denominator)
        else:
            self.lo, self.hi = raw

    def __add__(self, other):
        other = interval(other)
        return Interval(raw=(self.lo + other.lo, self.hi + other.hi))

    __radd__ = __add__

    def __neg__(self):
        return Interval(raw=(-self.hi, -self.lo))

    def __sub__(self, other):
        return self + -interval(other)

    def __rsub__(self, other):
        return interval(other) + -self

    def __mul__(self, other):
        other = interval(other)
        vals = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(raw=(min(vals)//SCALE, ceil_div(max(vals), SCALE)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.lo * other.hi > 0
        return self * Interval(raw=(SCALE*SCALE//other.hi,
                                    ceil_div(SCALE*SCALE, other.lo)))

    def sign(self):
        return 1 if self.lo > 0 else -1 if self.hi < 0 else 0


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def hull(a, b):
    a, b = interval(a), interval(b)
    return Interval(raw=(min(a.lo,b.lo), max(a.hi,b.hi)))


def log_small(value):
    # Positive atanh series on 1 <= value <= 5; monotone tail bound.
    t = (value-1)/(value+1)
    t2, power = t*t, t
    total = Interval(0)
    for j in range(140):
        total += power/(2*j+1)
        power *= t2
    tail = 2*power/(281*(1-t2))
    return 2*total + hull(0, tail)


def atan_inv(q):
    total = sum((Fraction((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(35)), Fraction(0))
    return hull(total, total-Fraction(1,71*q**71))


pi = 16*atan_inv(5)-4*atan_inv(239)
N = 1024
gamma0 = (sum((Interval(Fraction(1,j)) for j in range(1,N+1)), Interval(0))
          - 10*log_small(Interval(2)) - Fraction(1,2*N)
          + Fraction(1,12*N**2) - Fraction(1,120*N**4))
# Euler--Maclaurin remainder for H_N: first omitted term bounds the error.
gamma = gamma0 + hull(0, Fraction(1,252*N**6))


def bessel_j(n, x):
    a = x/2
    term = Interval(1)
    for j in range(1,n+1):
        term = term*a/j
    total = term
    t = -a*a
    for j in range(1,61):
        term = term*t/(j*(n+j))
        total += term
    return total+hull(0,term*t/(61*(n+61)))


def roots(n):
    # All positive J_n zeros are simple. For n>=1 consecutive roots
    # have spacing > pi, by comparison for sqrt(x) J_n with y''+y=0.
    xs = [Fraction(j,2) for j in range(2,21)]
    signs = [bessel_j(n,Interval(x)).sign() for x in xs]
    assert all(signs)
    out = []
    for i in range(len(xs)-1):
        if signs[i]==signs[i+1]:
            continue
        lo, hi = xs[i:i+2]
        while hi-lo > Fraction(1,10**19):
            mid = (lo+hi)/2
            sign = bessel_j(n,Interval(mid)).sign()
            assert sign
            if sign==signs[i]:
                lo = mid
            else:
                hi = mid
        out.append((lo,hi))
    return out


def pressure_coefficients(x):
    # Integer-order Y_0,Y_1 from the harmonic-number expansion and its derivative.
    a=x/2
    jvals=[bessel_j(n,x) for n in range(33)]
    t=-a*a
    term=Interval(1)
    harmonic=Interval(0)
    sums=[Interval(0),Interval(0)]
    for j in range(1,61):
        harmonic += Fraction(1,j)
        term = term*t/(j*j)
        sums[0] -= term*harmonic
        sums[1] -= j*term*harmonic
    h=harmonic+Fraction(1,61)
    nextterm=term*t/(61*61)
    for i in range(2):
        sums[i]+=hull(0, -(61**i)*nextterm*h)
    g=log_small(a)+gamma
    y=[(g*jvals[0]+sums[0])*2/pi,
       (g*jvals[1]-(jvals[0]+2*sums[1])/x)*2/pi]
    for n in range(1,32):
        y.append(2*n*y[n]/x-y[n-1])
    assert y[32].hi < y[31].lo < 0 and y[31].hi < 0
    # For n>=32 and x<=10, the absolute Y values increase by a factor >=5.
    tail=Interval(Fraction(5,2))/(-y[32])
    coeff=[]
    for n in range(32):
        j,z=jvals[n],y[n]
        den=j*j+z*z
        re=(j,z,-j,-z)[n%4]
        im=(-z,j,z,-j)[n%4]
        coeff.append(((2 if n else 1)*re/den,(2 if n else 1)*im/den))
    return coeff,tail


def count_ports(x, degree):
    coeff,tail=pressure_coefficients(x)
    trials=[(1,0),(0,1),(1,1),(1,-1),(1,2),(2,-1)]
    best=None
    for a,b in trials:
        signs=[]
        for index in range(32,-33,-1):
            c=Interval(Fraction(index,32))
            prev,cur=Interval(1),c
            val=Interval(0)
            for n,(re,im) in enumerate(coeff):
                cosine=prev if n==0 else cur
                val+=(a*re+b*im)*cosine
                if n:
                    prev,cur=cur,2*c*cur-prev
            rad=(abs(a)+abs(b))*tail
            sign=(val+hull(-rad,rad)).sign()
            if sign and (not signs or signs[-1][1]!=sign):
                signs.append((index,sign))
        changes=len(signs)-1
        if best is None or changes>best[0]:
            best=changes,a,b,[p for p,_ in signs]
    assert best[0]>degree
    return best


if __name__=='__main__':
    all_roots=[]
    for degree in range(1,10):
        for low,high in roots(degree):
            all_roots.append((low,high,degree))
    all_roots.sort()
    for i,(low,high,degree) in enumerate(all_roots):
        assert i==0 or low>all_roots[i-1][1]
        x=hull(low,high)
        assert bessel_j(0,x).sign()  # no coincident radial eigenfrequency
        changes,a,b,ports=count_ports(x,degree)
        print(f'ka={float(low):.8f}, degree={degree}, changes={2*changes}, '
              f'projection=({a},{b}), cosines/32={ports}')
