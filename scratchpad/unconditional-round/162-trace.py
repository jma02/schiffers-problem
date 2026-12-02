"""Rational trace weights, derivative tails, and far bounds below the first disk resonance.

Run ``python3 -IB scratchpad/unconditional-round/162-trace.py``. The trace_data
interface uses NumPy intervals for 164-compatible callers. The other public
functions return Fraction bounds and use only the Python standard library.
"""

from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from disk_equator import PI, usqrt
from disk_exterior import hankel_box
from quantitative_m2_cert import verify_constants


def j_interval(n, x):
    """Relative-accuracy rational bounds even when J_n(x) is below 10^-24."""
    t = (x / 2) ** n / factorial(n)
    total = t
    z = x * x / 4
    for m in range(1, 31):
        t *= -z / (m * (n + m))
        total += t
    t *= -z / (31 * (n + 31))
    # Terms from m=30 on decrease for all 0 < x <= 4.
    return min(total, total + t), max(total, total + t)


@lru_cache(maxsize=256)
def bessel_rows(x, order):
    """J and Y intervals at a positive rational argument at most four."""
    x = F(x)
    assert 0 < x <= 4 and order >= 1
    _, y0 = hankel_box(x, x)
    y = y0[:2]
    for n in range(1, order):
        y.append((2 * n / x) * y[n] - y[n - 1])
    return [(j_interval(n, x), (y[n].lo, y[n].hi)) for n in range(order + 1)]


def abs2_bounds(pair):
    def square(v):
        lo, hi = v
        return (0 if lo <= 0 <= hi else min(lo * lo, hi * hi), max(lo * lo, hi * hi))

    j, y = map(square, pair)
    return j[0] + y[0], j[1] + y[1]


@lru_cache(maxsize=256)
def hankel2_upper(radius, order):
    """Bounds simultaneously for every r >= radius, returned through order N."""
    radius = F(radius)
    anchor = min(radius, F(4))
    rows = bessel_rows(anchor, order)
    result = [abs2_bounds(row)[1] for row in rows]
    if radius > anchor:
        # r |H_0(r)|² increases to 2/pi; r |H_n(r)|² decreases for n >= 1.
        # Follows by y=r*sinh(t) in Nicholson's integral (161-shifted-enclosure).
        result[0] = 2 / (PI[0] * radius)
        for n in range(1, order + 1):
            result[n] *= anchor / radius
    return result


def ratio_previous(n, x):
    """Uniform upper bound on |H_{m-1}(x)/H_m(x)| for m >= n."""
    # Nicholson bounds the ratio by one. The recurrence improves it when
    # |H_m| >= (2(m-1)/x - 1)|H_{m-1}| is stronger.
    lower = 2 * (n - 1) / x - 1
    return 1 / lower if lower > 1 else F(1)


@lru_cache(maxsize=256)
def tail_bounds(a, radius=F(5, 2), order=16):
    """Bounds keyed by (j,p) for sum_{|n|>N} q_n |H_n(r)|^j(1+|n|/r)^p.

    Write M_n(v)=|H_n^(1)(v)|. By the Hankel recurrence and the two
    previous-order ratio bounds below, for n>=N the ratios of successive
    1/M_n(a) and M_n(R)/M_n(a) are at most inverse_ratio and
    quotient_ratio respectively. Indeed (2n/R+cr)/(2n/a-cx) decreases
    in n. Also q_n=2/[pi b_n M_n(a)^2]. Hence the nth summand (with both
    signs) beyond N is at most base*initial*z**(n-N) before inserting
    the derivative weight. Nicholson's monotonicity passes from R to all
    r>=R. The three moments below exactly sum the extra polynomials.

    The radial derivative satisfies |H_n'| <= (1+n/r) M_n and the
    angular derivative is bounded by (n/r) M_n after polar normalization.
    A directional derivative with both terms must account for both factors.
    """
    a, radius = F(a), F(radius)
    assert 0 < a < F(5, 2) and a < radius and order >= 8
    assert j_interval(0, a)[0] > 0
    cx = ratio_previous(order, a)
    cr = ratio_previous(order, radius)
    inverse_ratio = 1 / (2 * order / a - cx)
    quotient_ratio = (2 * order / radius + cr) * inverse_ratio
    assert 0 < inverse_ratio < 1 and 0 < quotient_ratio < 1
    h2 = abs2_bounds(bessel_rows(a, order)[order])[0]
    m2 = hankel2_upper(radius, order)[order]
    # For n>=N+1 the real DtN term is >= n-a*cx. Alternating Bessel
    # series give a J_{n+1}/J_n <= 2 a²/[4(n+1)-a²]. The lambda term is
    # nonnegative, so these bounds give a positive lower bound for b_n.
    first = order + 1
    b = 2 * first - a * cx - 2 * a * a / (4 * (first + 1) - a * a)
    assert h2 > 0 and b > 0
    base = 4 / (PI[0] * b * h2)
    tails = {}
    for j, initial in enumerate((F(1), usqrt(m2), m2)):
        z = inverse_ratio ** (2 - j) * quotient_ratio**j
        assert 0 < z < 1
        s0, s1, s2 = z / (1 - z), z / (1 - z) ** 2, z * (1 + z) / (1 - z) ** 3
        h = 1 + F(order) / radius
        moments = (
            s0,
            h * s0 + s1 / radius,
            h * h * s0 + 2 * h * s1 / radius + s2 / radius**2,
        )
        for p, moment in enumerate(moments):
            tails[j, p] = base * initial * moment
    return tails


def weight_rows(a, multipliers, order=16):
    """Return (lambda, [(lower,upper), ...]) for positive weighted q rows.

    The n>=1 entries include both angular modes, i.e. they equal 2 q_n.
    A multiplier is omitted if positivity of any denominator is unverified.
    """
    a = F(a)
    # J_1(x) >= (x/2)(1-x²/8) > 0 up to 5/2 by alternating series.
    # Thus J_0'=-J_1<0 there. The positive endpoint leaves every smaller
    # filled disk strictly below its first Dirichlet resonance.
    assert 0 < a < F(5, 2) and order >= 8
    assert j_interval(0, a)[0] > 0
    rows = bessel_rows(a, order)
    result = []
    for lam in map(F, multipliers):
        assert lam >= 0
        q = []
        for n, ((jl, jh), (yl, yh)) in enumerate(rows):
            assert jl > 0
            dl, dh = lam * jl - yh, lam * jh - yl
            if dl <= 0:
                break
            w = 1 if n == 0 else 2
            q.append((w * jl / dh, w * jh / dl))
        if len(q) == order + 1:
            result.append((lam, q))
    if not result:
        raise ValueError("No positive trace weight for the supplied multipliers.")
    return result


def trace_data(a, multipliers, radius=F(5, 2), order=16):
    """164-compatible float interval weight rows and upper tails keyed by (j,p)."""
    from soft_disk_cert_ia import Iv, const, dn, up

    t = {
        key: Iv(0, const(val).hi) for key, val in tail_bounds(a, radius, order).items()
    }
    result = []
    for lam, row in weight_rows(a, multipliers, order):
        q = [Iv(dn(float(lo)), up(float(hi))) for lo, hi in row]
        result.append((const(lam), q, sum(q, t[0, 0])))
    return result, t


def far_bound(a, multipliers, radius=32, order=16):
    """Rational upper bound for sup_{r>=radius}|u^s|, by the trace ball."""
    tails = tail_bounds(a, radius, order)
    mag2 = hankel2_upper(radius, order)
    bounds = []
    for lam, row in weight_rows(a, multipliers, order):
        q = [hi for lo, hi in row]
        t0 = tails[0, 0] + sum(q)
        t1 = tails[1, 0] + sum(v * usqrt(h) for v, h in zip(q, mag2))
        t2 = tails[2, 0] + sum(v * h for v, h in zip(q, mag2))
        bounds.append(usqrt(1 + lam * lam) * (t1 + usqrt(t0 * t2)) / 2)
    return min(bounds)


if __name__ == "__main__":
    verify_constants()
    for a in (F(37, 20), F(19, 10)):
        sample = [F(x, 2) for x in (3, 4, 5, 6, 7, 8, 10, 12, 16, 24)]
        tails = tail_bounds(a)
        print(f"a={a}, N=16, R=5/2")
        for j in range(3):
            print(
                "j=",
                j,
                "  p=0,1,2 bounds:",
                *(f"{float(tails[j, p]):.4e}" for p in range(3)),
            )
        far = far_bound(a, sample)
        m = (10**8 * far).__ceil__()
        print(f"Far pressure for r>=32 <= {m}/10^8")
        assert far < 1
