"""Exact circular two-ray jet recurrence, q=3,4 in Q(sqrt(2))."""
from fractions import Fraction as F
from math import prod


class Quad:
    def __init__(self, a=0, b=0):
        if isinstance(a, Quad):
            self.a, self.b = a.a, a.b
        else:
            self.a, self.b = F(a), F(b)

    def __add__(self, other):
        other = Quad(other)
        return Quad(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-Quad(other))

    def __rsub__(self, other):
        return Quad(other) - self

    def __mul__(self, other):
        other = Quad(other)
        return Quad(self.a * other.a + 2 * self.b * other.b,
                    self.a * other.b + self.b * other.a)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = Quad(other)
        norm = other.a**2 - 2 * other.b**2
        return self * Quad(other.a / norm, -other.b / norm)

    def __repr__(self):
        return str(self.a) if self.b == 0 else f'({self.a}, {self.b})'


def angular_weights(q, p, mode):
    # Scaled sines. Equal parity of all relevant modes cancels the common scale.
    if q == 3:
        table = [0, 1, 1, 2, 1, 1, 0, -1, -1, -2, -1, -1]
    else:
        a, b = Quad(1, 1), Quad(0, 1)
        table = [0, 1, 1, a, b, a, 1, 1, 0, -1, -1, -a, -b, -a, -1, -1]
    return Quad(table[p * mode % (4*q)])


def obstruction(q, p, n, t, radial=0):
    rows = [{0: Quad(1)}]
    for j in range(1, 2*q + 1):
        forcing = {}
        for h in range(j-1):
            for a in range(h+1):
                for offset, value in rows[j-2-h].items():
                    mode = offset + 2*a - h
                    factor = t*(a+1)*(h-a+1)
                    if 2*a == h:
                        factor += radial*(a+1)
                    forcing[mode] = forcing.get(mode, Quad()) - factor*value
        row = {l: value / ((j-l)*(2*n+j+l)) for l, value in forcing.items()}
        trace = sum((angular_weights(q, p, l)*v for l, v in row.items()), Quad())
        if j == 2*q:
            return trace
        row[j] = -trace/angular_weights(q, p, j)
        rows.append(row)


def interpolate(values):
    result = [Quad() for _ in values]
    for i, value in enumerate(values):
        basis = [F(1)]
        for j in range(len(values)):
            if i == j:
                continue
            basis = [(0 if m == len(basis) else -j*basis[m])
                     + (0 if m == 0 else basis[m-1]) for m in range(len(basis)+1)]
        denominator = prod(i-j for j in range(len(values)) if i != j)
        for m, coefficient in enumerate(basis):
            result[m] += value * (coefficient / denominator)
    return result


def main():
    for n in range(3, 31, 3):
        for t in [F(1, 7), 1, 11, 6*(n*n+6*n+7)]:
            answer = obstruction(3, 1, n, t)
            formula = F(t*n*(n+3)*(t-6*(n*n+6*n+7)), 4*prod(n+i for i in range(1, 6)))
            assert answer.a == formula and answer.b == 0
    print('40 exact q=3 recurrence checks passed')
    for n in range(7):
        for t in range(4):
            for radial in range(4):
                factor = t*n*(n+3)*(t+F(3, 4)*radial-6*(n*n+6*n+7))
                actual = obstruction(3, 1, n, t, radial)*4*prod(n+i for i in range(1, 6))
                assert (actual-factor).a == (actual-factor).b == 0
    print('112 exact q=3 checks including the extra radial meridian potential')
    for p in [1, 3]:
        samples = []
        s = Quad(0, 1 if p == 1 else -1)
        for n in range(9):
            scale = prod(n+i for i in range(1, 8))
            x = n*(n+8)
            values = []
            for t in range(5):
                qvalue = (3-s)*t**2 - ((20+19*s)*x+196+299*s)*t
                qvalue += 16*((2+s)*x**2+(50+22*s)*x+312+105*s)
                expected = -t*n*(n+4)*qvalue/16
                actual = scale*obstruction(4, p, n, t)
                assert (actual-expected).a == (actual-expected).b == 0
                for radial in range(1, 5):
                    qrad = qvalue+radial**2+radial*((4-s)*t-(8+10*s)*x-(88+150*s))
                    expected_radial = -t*n*(n+4)*qrad/16
                    result = scale*obstruction(4, p, n, t, radial)-expected_radial
                    assert result.a == result.b == 0
                values.append(actual)
            samples.append(interpolate(values))
        print('225 exact q=4 polynomial-identity samples including radial potentials for p=', p)
        print('q=4, p=', p, '(coefficients in ascending powers of n)')
        for degree in [1, 2, 3]:
            print('degree', degree, interpolate([sample[degree] for sample in samples]))
    s = Quad(0, 1)
    for total in range(3):
        for radial in range(3):
            t = (16*(2+s)*total+16*(50+22*s)-(8+10*s)*radial)/(20+19*s)
            xy = ((3-s)*t*t-(196+299*s)*t+16*(312+105*s)+radial**2
                  + radial*((4-s)*t-88-150*s))/(16*(2+s))
            real = (27136*total**2-915*radial**2-912304+360720*total
                    + 108052*radial+11376*total*radial)
            irrational = (1497*radial**2-(118552+14144*total)*radial
                          - 35072*total**2-1459456*total-11826944)
            assert 59248*xy.a == real and 118496*xy.b == irrational
    for radial in range(32):
        assert radial*(9*radial-8) % 16 or (13*radial**2+20*radial+16) % 32
    print('Exact trace/product expansions and all 32 modular residue exclusions passed')


if __name__ == '__main__':
    main()
