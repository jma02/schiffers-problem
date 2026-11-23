"""Exact rational bounds for one grazing Gaussian against all soft K inside B_3."""
from fractions import Fraction as F
from math import factorial, prod


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        other = interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) - self

    def __mul__(self, other):
        other = interval(other)
        values = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.lo * other.hi > 0
        return self * Interval(1/other.hi, 1/other.lo)

    def square(self):
        bounds = [self.lo**2, self.hi**2]
        return Interval(0 if self.lo <= 0 <= self.hi else min(bounds), max(bounds))


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def sin_cos(x, parity):
    # Taylor through degree parity+60, with the Lagrange unit derivative bound.
    n = parity + 60
    total = sum(F((-1)**j*x**(2*j+parity), factorial(2*j+parity)) for j in range(31))
    error = F(x**(n+1), factorial(n+1))
    return Interval(total-error, total+error)


def spherical_tables(x, max_degree):
    sine, cosine = sin_cos(x, 1), sin_cos(x, 0)
    singular = [-cosine/x, -cosine/(x*x)-sine/x]
    for ell in range(1, max_degree):
        singular.append((2*ell+1)*singular[-1]/x-singular[-2])
    regular = []
    for ell in range(max_degree+1):
        leading = F(x**ell, prod(range(1, 2*ell+2, 2)))
        term = total = F(1)
        for j in range(1, 32):
            term *= F(-x*x, 2*j*(2*ell+2*j+1))
            total += term
        # All subsequent alternating terms decrease for x <= 7.
        error = abs(term)*F(x*x, 64*(2*ell+65))
        regular.append(leading*Interval(total-error, total+error))
    return regular, singular


def main():
    # For every plane receiver and every K in B_3, normalized |M| is at most
    # sqrt(101) sum (2l+1)/(10-y_l(3)/j_l(3)).
    c, z, cutoff = 10, 3, 13
    js, ys = spherical_tables(z, cutoff)
    assert (ys[0]/js[0]).hi < c
    partial = sum((2*l+1)*js[l]/(c*js[l]-ys[l]) for l in range(cutoff+1))
    assert ys[-1].hi < ys[-2].lo < -1
    # Recurrence preserves y_l<-1 decreasing. The Poisson bound gives
    # j_l(z) <= z**l/(2l+1)!!, with j_l(z)>0 for z<pi.
    first = cutoff+1
    tail = F(z**first, prod(range(1, 2*first, 2)))/(1-F(z, 2*first+1))
    upper_sq = (1+c*c)*(partial.hi+tail)**2
    assert upper_sq < F(206, 10)**2

    # True B_7, incidence direction d, waist 7 e_x, e_x perpendicular to d.
    # For von Mises-Fisher width tau, the real zonal multiplier is positive
    # for tau>|p| and exceeds 1-(l(l+1)+|p|^2)/(2*tau).
    tau, waist = 200, 7
    j, y = spherical_tables(7, 6)
    intensity = F(0)
    for ell in range(7):
        weight = 1-F(ell*(ell+1)+waist*waist, 2*tau)
        coefficient = j[ell].square()/(j[ell].square()+y[ell].square())
        intensity += (2*ell+1)*weight*coefficient.lo
    assert intensity > F(233, 10)
    print("Uniform bound |M|/(4*pi) < 20.6 for all admissible K in B_3")
    print("Tangent receiver -Im(M)/(4*pi) > 23.3 for true B_7")
    print("Guard squared upper bound diagnostic", float(upper_sq))
    print("Outer one-sided lower bound diagnostic", float(intensity))


if __name__ == "__main__":
    main()
