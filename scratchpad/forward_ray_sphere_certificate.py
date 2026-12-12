"""Verify the rational bounds in the forward-line example of finite-list/finite_list.tex."""

from dataclasses import dataclass
from fractions import Fraction
from math import comb, factorial, prod


@dataclass(frozen=True)
class Interval:
    lo: Fraction
    hi: Fraction

    def __add__(self, other):
        other = interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __mul__(self, other):
        other = interval(other)
        products = [x * y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.lo * other.hi > 0
        return self * Interval(1 / other.hi, 1 / other.lo)


def interval(value):
    if isinstance(value, Interval):
        return value
    return Interval(Fraction(value), Fraction(value))


def trig_at_two(parity):
    """Bracket sine (odd) or cosine (even) by consecutive Taylor sums."""
    sums = []
    for last in (14, 15):
        sums.append(sum(
            Fraction((-1)**j * 2**(2*j + parity), factorial(2*j + parity))
            for j in range(last + 1)
        ))
    return Interval(min(sums), max(sums))


def verify():
    degree = 8
    sine, cosine = trig_at_two(1), trig_at_two(0)
    j = [sine / 2, sine / 4 - cosine / 2]
    y = [-cosine / 2, -cosine / 4 - sine / 2]
    for ell in range(1, degree):
        factor = Fraction(2*ell + 1, 2)
        j.append(factor * j[-1] - j[-2])
        y.append(factor * y[-1] - y[-2])
    assert y[2].hi < -Fraction(1, 2) and y[2].hi < y[1].lo and y[1].hi < 0

    powers = [interval(0) for _ in range(degree + 1)]
    for ell in range(degree + 1):
        denominator = j[ell] * j[ell] + y[ell] * y[ell]
        real = j[ell] * j[ell] / denominator
        imag = -(j[ell] * y[ell] / denominator)
        # Real plus imaginary part after multiplication by i to powers 0..3.
        rotations = (real + imag, real - imag, -real - imag, imag - real)
        for m in range(ell + 1):
            factor = Fraction(
                (2*ell + 1) * factorial(ell + m),
                2 * 4**m * factorial(m) * factorial(ell - m),
            )
            coefficient = factor * rotations[(m - 1) % 4]
            for power in range(m + 1):
                powers[power] += coefficient

    floors = []
    for i in range(degree + 1):
        bernstein = sum(
            Fraction(comb(i, t), comb(degree, t)) * powers[t] for t in range(i + 1)
        )
        lower, upper = (1000 * bound // 1 for bound in (bernstein.lo, bernstein.hi))
        assert lower == upper
        floors.append(lower)
    assert floors == [999, 1146, 1242, 1284, 1267, 1190, 1057, 873, 646]

    # e^2 < 8. The ratio 2(l+2)/((2l-1)(l+1)) is < 1/5 from l=9 onward.
    ell = degree + 1
    first_tail_term = Fraction(
        (2*ell - 1) * (2*ell + 1) * (ell + 1) * 2**ell,
        prod(range(1, 2*ell + 2, 2)),
    )
    tail_bound = Fraction(8, 4) * first_tail_term * Fraction(5, 4)
    assert tail_bound < Fraction(7, 1000)
    assert Fraction(min(floors), 1000) - 2 * tail_bound > 0
    print(f"Bernstein floors {floors}. Complex tail at most {tail_bound}.")


if __name__ == "__main__":
    verify()
