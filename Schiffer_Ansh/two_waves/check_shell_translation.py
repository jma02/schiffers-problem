"""Independent numerical check of the first variations in shell-translation-forms.md.

Requires mpmath. The proof uses large-order estimates, not numerical roots.
The direct computation differentiates BOTH entries before integrating and
does not use the symmetry of the bracket to obtain the second contribution.
"""

from functools import lru_cache
from itertools import combinations, combinations_with_replacement

import mpmath as mp

mp.mp.dps = 55
orders = (-20, -1, 1, 20)
odd = (151, 451)
even = (304, 606)
frequencies = odd + even
assert all(abs(L - K) > 80 for L, K in combinations(frequencies, 2))
J, Y = mp.besselj, mp.bessely


def gap(a, b, j):
    return J(j, a)*Y(j, b) - Y(j, a)*J(j, b)


a, b = mp.findroot(lambda x, y: (gap(x, y, 1), gap(x, y, 20)), (20, 26.3))
assert 19 < a < 20 and 2*mp.pi < b-a < 7
assert max(abs(gap(a, b, j)) for j in (1, 20)) < mp.mpf("1e-48")


@lru_cache(None)
def values(j, r):
    if j < 0:
        return tuple((-1)**(-j)*z for z in values(-j, r))
    return J(j, r), Y(j, r)


def radial(j, coefficients, r):
    x, y = coefficients
    u, v = values(j, r)
    u1, v1 = values(j+1, r)
    f = x*u + y*v
    return f, j*f/r - (x*u1 + y*v1)


def base(j):
    u, v = values(abs(j), a)
    return v, -u


def slope(j):
    return radial(abs(j), base(j), b)[1]


@lru_cache(None)
def cardinal(j):
    x, y = values(j, a)
    z, w = values(j, b)
    det = z*y - w*x
    return y/det, -x/det


def sigma(j):
    return 1 if j >= 0 else (-1)**(-j)


def field(m, shift=0, power=0):
    # Each cosine has Fourier coefficients 1/2 at both signs.
    j = m + shift
    coefficients = base(m) if not shift else tuple(
        -slope(m)*x/2 for x in cardinal(abs(j)))
    return j+power, tuple((-1)**power*sigma(j)*x for x in coefficients)


def bracket(first, second, r):
    j, c = first
    k, d = second
    if j + k:
        return mp.mpf(0)
    f, df = radial(j, c, r)
    g, dg = radial(k, d, r)
    return 2*mp.pi*r*(f*dg - g*df)


def direct(m, n, power, r):
    return sum(bracket(field(m, shift), field(n, 0, power), r)
               + bracket(field(m), field(n, shift, power), r)
               for L in frequencies for shift in (-L, L))


def term(m, n, L):
    A, B = cardinal(L-m)
    c, s = base(n)
    return slope(m)*sigma(n)*(A*s - B*c)


def predicted(m, n, power):
    L = power + m + n
    if L not in frequencies:
        return mp.mpf(0)
    return 2*(term(n, m, L) - (-1)**power*term(m, n, L))


def check(symmetric):
    pairs = list((combinations_with_replacement if symmetric else combinations)(orders, 2))
    powers = []
    for s in sorted({m+n for m, n in pairs}):
        candidates = odd if (s + int(symmetric)) % 2 else even
        powers.extend(L-s for L in candidates[:1 if s else 2])
    assert len(powers) == len(pairs) == (10 if symmetric else 6)
    matrix = []
    for power in powers:
        row = []
        for m, n in pairs:
            expected = predicted(m, n, power)
            for r in ((a+b)/2, (a+2*b)/3):
                value = direct(m, n, power, r)
                assert (abs(value/expected - 1) < mp.mpf("1e-43")
                        if expected else value == 0)
            row.append(value)
        scale = max(map(abs, row))
        assert scale
        matrix.append([v/scale for v in row])
    # The two columns at sum zero can have very different sizes.
    for i in range(len(pairs)):
        scale = max(abs(row[i]) for row in matrix)
        assert scale
        for row in matrix:
            row[i] /= scale
    det = abs(mp.det(mp.matrix(matrix)))
    assert det > mp.mpf("0.1")
    print("symmetric" if symmetric else "skew", len(pairs),
          "scaled absolute determinant", mp.nstr(det, 16), "orders", powers)


if __name__ == "__main__":
    print("a, b", mp.nstr(a, 19), mp.nstr(b, 19))
    check(True)
    check(False)
