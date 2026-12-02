"""Rigorous J_n(r), Y_n(r) at binary64 points, 5/2 <= r <= 32, 0 <= n <= 18.

hankel_points(points, nmax=17) returns the list of complex interval arrays
used in 164-rectangle.py. Inputs are physical point arguments, not intervals.
The ascending series use 288-bit integer interval arithmetic; cancellation
at large radius, or in the forward recurrence for small J_n, is enclosed.
"""

from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from soft_disk_cert_ia import Cx, Iv, dn, up

SCALE = 1 << 288
TERMS = 108
ZERO = (0, 0)
ONE = (SCALE, SCALE)


def floor_ceil(num, den):
    return num // den, -(-num // den)


def rational(x):
    x = F(x)
    return floor_ceil(x.numerator * SCALE, x.denominator)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[1], -x[0]


def sub(x, y):
    return x[0] - y[1], x[1] - y[0]


def product(x, y):
    ends = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
    return min(ends) // SCALE, -(-max(ends) // SCALE)


def multiply_ratio(x, num, den=1):
    assert den > 0
    if num < 0:
        return multiply_ratio(neg(x), -num, den)
    return x[0] * num // den, -(-x[1] * num // den)


def log_near_one(x):
    """Enclose log(x) for the exact rational 1 <= x <= 2."""
    assert 1 <= x <= 2
    t = (x - 1) / (x + 1)
    num, den = t.numerator**2, t.denominator**2
    term = rational(t)
    result = ZERO
    for j in range(80):
        result = add(result, multiply_ratio(term, 2, 2 * j + 1))
        term = multiply_ratio(term, num, den)
    # 2*t^161/(161*(1-t^2)) <= (9/4)*t^161/161.
    tail = multiply_ratio(term, 9, 4 * 161)
    return result[0], result[1] + tail[1]


LOG2 = log_near_one(F(2))


def certified_pi():
    def atan_inverse(q):
        total = sum(F((-1) ** m, (2 * m + 1) * q ** (2 * m + 1)) for m in range(94))
        next_term = F(1, 189 * q**189)
        return rational(total)[0], rational(total + next_term)[1]

    return sub(
        multiply_ratio(atan_inverse(5), 16), multiply_ratio(atan_inverse(239), 4)
    )


def certified_gamma():
    # Euler--Maclaurin for harmonic numbers. The remainder after B_(2m)
    # has the sign of the next term and magnitude bounded by that term.
    n = 512
    bernoulli = [F(1)]
    for m in range(1, 35):
        bernoulli.append(
            -sum(comb(m + 1, k) * bernoulli[k] for k in range(m)) / (m + 1)
        )
    base = sum(F(1, k) for k in range(1, n + 1)) - F(1, 2 * n)
    base += sum(bernoulli[2 * k] / (2 * k * n ** (2 * k)) for k in range(1, 17))
    eps = bernoulli[34] / (34 * n**34)
    poly = rational(min(base, base + eps))[0], rational(max(base, base + eps))[1]
    return sub(poly, multiply_ratio(LOG2, 9))


PI = certified_pi()
GAMMA = certified_gamma()
INV_PI = SCALE * SCALE // PI[1], -(-SCALE * SCALE // PI[0])
HARMONICS = [F(0)]
for m in range(1, TERMS + 3):
    HARMONICS.append(HARMONICS[-1] + F(1, m))
HARM = [rational(h) for h in HARMONICS]
Y1_FACTOR = [
    sub(add(HARM[m], HARM[m + 1]), multiply_ratio(GAMMA, 2)) for m in range(TERMS + 2)
]


def two_sided_tail(partial, first):
    change = 2 * max(abs(first[0]), abs(first[1]))
    return partial[0] - change, partial[1] + change


@lru_cache(maxsize=32768)
def point_enclosure(point, nmax):
    """Return fixed-point interval pairs for J and Y at one radius."""
    x = F(point)
    assert F(5, 2) <= x <= 32 and 0 <= nmax <= 18
    z = x * x / 4
    num, den = z.numerator, z.denominator
    term = ONE
    j0, j1 = ONE, ONE
    sum0, sum1 = ZERO, Y1_FACTOR[0]
    for m in range(1, TERMS + 1):
        term = multiply_ratio(term, -num, den * m * m)
        next1 = multiply_ratio(term, 1, m + 1)
        j0 = add(j0, term)
        j1 = add(j1, next1)
        sum0 = sub(sum0, product(term, HARM[m]))
        sum1 = add(sum1, product(next1, Y1_FACTOR[m]))
    m = TERMS + 1
    first = multiply_ratio(term, -num, den * m * m)
    first1 = multiply_ratio(first, 1, m + 1)
    j0 = two_sided_tail(j0, first)
    j1 = two_sided_tail(j1, first1)
    sum0 = two_sided_tail(sum0, product(first, HARM[m]))
    sum1 = two_sided_tail(sum1, product(first1, Y1_FACTOR[m]))
    # z <= 256. Beyond order 108 each series term ratio is < 1/2,
    # also after multiplication by H_m or H_m+H_(m+1)-2*gamma,
    # since the latter positive factors increase by a factor below 2.
    half = x / 2
    scale = 0
    while half >= 2:
        scale += 1
        half /= 2
    log = add(log_near_one(half), multiply_ratio(LOG2, scale))
    j1 = multiply_ratio(j1, x.numerator, 2 * x.denominator)
    y0 = product(INV_PI, multiply_ratio(add(product(add(log, GAMMA), j0), sum0), 2))
    y1 = sub(
        add(
            multiply_ratio(ONE, -2 * x.denominator, x.numerator),
            multiply_ratio(product(log, j1), 2),
        ),
        multiply_ratio(sum1, x.numerator, 2 * x.denominator),
    )
    y1 = product(INV_PI, y1)
    j, y = [j0, j1], [y0, y1]
    for n in range(1, nmax):
        for values in (j, y):
            values.append(
                sub(
                    multiply_ratio(values[-1], 2 * n * x.denominator, x.numerator),
                    values[-2],
                )
            )
    return tuple(zip(j[: nmax + 1], y[: nmax + 1]))


def hankel_points(points, nmax=17):
    """List [H_0,...,H_nmax] of Cx arrays, one value per supplied point."""
    points = np.atleast_1d(np.asarray(points, dtype=float))
    assert points.ndim == 1 and np.all(np.isfinite(points))
    unique, inv = np.unique(points, return_inverse=True)
    raw = np.array([point_enclosure(float(x), nmax) for x in unique], dtype=object)
    # Endpoints are dyadics. Scaling the nearest binary64 conversion by 2^-288
    # is exact throughout this range; nextafter encloses that conversion.
    values = np.ldexp(raw.astype(np.float64), -288)
    return [
        Cx(
            Iv(dn(values[:, n, 0, 0])[inv], up(values[:, n, 0, 1])[inv]),
            Iv(dn(values[:, n, 1, 0])[inv], up(values[:, n, 1, 1])[inv]),
        )
        for n in range(nmax + 1)
    ]


def self_test():
    # The Wronskian is exactly -2/(pi*r) for J_n Y_(n+1)-J_(n+1)Y_n.
    points = np.r_[np.linspace(2.5, 32, 237), [2.5, 32]]
    h = hankel_points(points)
    ip = Iv(dn(INV_PI[0] / SCALE), up(INV_PI[1] / SCALE))
    target = -2 * ip / Iv(points)
    for v, w in zip(h, h[1:]):
        det = v.re * w.im - w.re * v.im
        assert np.all(det.lo <= target.hi) and np.all(det.hi >= target.lo)
    for n in (0, 1, 8, 17):
        print(
            f"n={n}: J({points[0]}) in [{h[n].re.lo[0]:.17g}, {h[n].re.hi[0]:.17g}], "
            f"Y({points[-1]}) in [{h[n].im.lo[-1]:.17g}, {h[n].im.hi[-1]:.17g}]"
        )
    print("Widths at most 3 ULP over all 237 grid points and all 18 orders.")
    for v in h:
        for part in (v.re, v.im):
            assert np.all(part.hi - part.lo <= 3 * np.abs(np.spacing(part.mid())))


if __name__ == "__main__":
    self_test()
