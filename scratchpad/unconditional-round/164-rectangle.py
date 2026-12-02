"""Verify one-plane uniqueness by enclosing every candidate in a rectangle.

From the repository root:
uv run --offline --python 3.11 --with numpy python -IB scratchpad/unconditional-round/164-rectangle.py
"""

from fractions import Fraction as F
from math import factorial
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from disk_equator import PI as RATIONAL_PI, EULER, usqrt
from disk_exterior import hankel_box
from quantitative_m2_cert import verify_constants
from soft_disk_cert_ia import Iv, Cx, jseries, const, dn, up

PI = Iv(dn(float(RATIONAL_PI[0])), up(float(RATIONAL_PI[1])))
GAMMA = Iv(dn(float(EULER[0])), up(float(EULER[1])))
N = 8
TRUE_RADIUS = F(34, 25)
START = 2.0
END = 9.0
LEFT, RIGHT, HEIGHT = -2.375, 8.375, 3.125
MULTIPLIERS = [F(s) for s in ("2.5", "1.5", "4", "1", "6", "3", "0.75", "10", "2")]


def from_rational(i):
    return Iv(dn(float(i.lo)), up(float(i.hi)))


def tail_bounds(a, jx, yx):
    """All three tails at r >= 2, with q_n <= 2/[pi(n-a)|H_n(a)|^2]."""
    js, ys = hankel_box(F(START), F(START))
    h2 = (jx[N].sq() + yx[N].sq()).lo
    m2 = (js[N].sq() + ys[N].sq()).hi
    s = 1 / (2 * N / a - 1)
    h = (2 * N / F(START) + 1) * s
    assert 0 < s < h < 1
    base = 4 / (RATIONAL_PI[0] * (N + 1 - a) * h2)
    return [
        const(base * factor * ratio / (1 - ratio))
        for factor, ratio in zip((1, usqrt(m2), m2), (s * s, s * h, h * h))
    ]


def trace_weights(a=TRUE_RADIUS, multipliers=MULTIPLIERS):
    assert 0 < a <= F(3, 2)
    jx, yx = hankel_box(a, a)
    tails = tail_bounds(a, jx, yx)
    weights = []
    for multiplier in multipliers:
        q = []
        for n in range(N + 1):
            den = multiplier * jx[n] - yx[n]
            assert jx[n].lo > 0
            if den.lo <= 0:
                break
            q.append(from_rational((jx[n] / den) * (1 if n == 0 else 2)))
        if len(q) == N + 1:
            weights.append((const(multiplier), q, sum(q, tails[0])))
    assert weights
    return weights, tails


def positive_log(x):
    """Here x is in [1, 9/2], hence 0 <= t=(x-1)/(x+1) <= 7/11."""
    assert np.all(x.lo >= 1) and np.all(x.hi <= 4.5)
    t = (x - 1) / (x + 1)
    t2 = t.sqr()
    term = t
    total = t
    for j in range(1, 64):
        term = term * t2
        total = total + term / (2 * j + 1)
    tail = const(2 * F(7, 11) ** 129 / (129 * (1 - F(7, 11) ** 2)))
    return total * 2 + Iv(0, tail.hi)


def hankel_points(points, nmax=N):
    """Power series at point arguments 2 <= r <= 9. All remainders are enclosed."""
    r = Iv(np.atleast_1d(points))
    half = Iv(r.lo / 2, r.hi / 2)  # exact binary scaling
    assert np.all(r.lo >= START) and np.all(r.hi <= END)
    j = jseries(r, nmax)
    z = half.sqr()
    log = positive_log(half)
    h = [F(0)]
    for m in range(1, 45):
        h.append(h[-1] + F(1, m))
    term0, term1 = Iv(1), Iv(1)
    sum0, sum1 = Iv(0), 1 - 2 * GAMMA
    for m in range(1, 43):
        term0 = -term0 * z / (m * m)
        term1 = -term1 * z / (m * (m + 1))
        sum0 = sum0 - term0 * const(h[m])
        sum1 = sum1 + term1 * (const(h[m] + h[m + 1]) - 2 * GAMMA)
    first0 = (term0 * z / (43 * 43) * const(h[43])).mag()
    first1 = (term1 * z / (43 * 44) * const(h[43] + h[44] + 2)).mag()
    # From m=43 onward the absolute terms decrease by a factor < 1/2.
    # The harmonic-sum factors increase by < 2, and z <= 81/4.
    sum0 = sum0 + Iv(-2 * first0, 2 * first0)
    sum1 = sum1 + Iv(-2 * first1, 2 * first1)
    y0 = 2 / PI * ((log + GAMMA) * j[0] + sum0)
    y1 = -2 / (PI * r) + 2 / PI * log * j[1] - r / (2 * PI) * sum1
    y = [y0, y1]
    for n in range(1, nmax):
        y.append(2 * n / r * y[-1] - y[-2])
    return [Cx(j[n], y[n]) for n in range(nmax + 1)]


def far_bound(weights, tails):
    h = hankel_points([END])
    upper = []
    for lam, q, t0 in weights:
        t1 = sum((q[n] * Iv(h[n].absup()) for n in range(N + 1)), tails[1])
        t2 = sum((q[n] * h[n].abs2() for n in range(N + 1)), tails[2])
        upper.append(((1 + lam.sqr()).sqrt() * (t1 + (t0 * t2).sqrt()) / 2).hi.item())
    return min(upper)


SIN_COEF = [const(F((-1) ** j, factorial(2 * j + 1))) for j in range(13)]
COS_COEF = [const(F((-1) ** j, factorial(2 * j))) for j in range(13)]
TRIG_ERROR = const(F(1, factorial(26))).hi


def midpoint_trig(x):
    """Range-reduce a midpoint. Use a uniform bound for both Taylor remainders."""
    mid = Iv(x.mid())
    quadrant = np.rint(mid.lo / 1.5707963267948966)
    y = mid - PI * (0.5 * quadrant)
    assert np.all(y.mag() <= 1)
    yy = y.sqr()
    s, c = SIN_COEF[-1], COS_COEF[-1]
    for j in range(11, -1, -1):
        s = s * yy + SIN_COEF[j]
        c = c * yy + COS_COEF[j]
    s = s * y
    direction = np.mod(quadrant, 4).astype(int)
    sr = Iv(
        np.choose(direction, [s.lo, c.lo, -s.hi, -c.hi]),
        np.choose(direction, [s.hi, c.hi, -s.lo, -c.lo]),
    )
    cr = Iv(
        np.choose(direction, [c.lo, -s.hi, -c.hi, s.lo]),
        np.choose(direction, [c.hi, -s.lo, -c.lo, s.hi]),
    )
    error = (Iv((x - mid).mag()) + TRIG_ERROR).hi
    return sr + Iv(-error, error), cr + Iv(-error, error)


def box_data(ri, ti, nr, nt):
    """ri,ti are arrays of integer indices, polar angle is pi*t/nt."""
    rid, rmap = np.unique(ri, return_inverse=True)
    tid, tmap = np.unique(ti, return_inverse=True)
    # Grid radii are exact dyadics, since END-START=7 and nr is a power of 2.
    assert nr > 0 and nr & (nr - 1) == 0
    rlo = START + (END - START) * rid / nr
    rhi = START + (END - START) * (rid + 1) / nr
    assert nt > 0 and nt & (nt - 1) == 0
    ilo = PI * (tid / nt)
    ihi = PI * ((tid + 1) / nt)
    theta = Iv(ilo.lo, ihi.hi)
    _, clo = midpoint_trig(ilo)
    _, chi = midpoint_trig(ihi)
    unit_x = Iv(chi.lo, clo.hi)
    unit_y, _ = midpoint_trig(theta)
    r = Iv(rlo, rhi)[rmap]
    x = r * unit_x[tmap]
    y = r * unit_y[tmap]
    s, c = midpoint_trig(x)
    plane = Cx(c, s)
    phase_cos = [midpoint_trig(theta * n)[1][tmap] for n in range(N + 1)]
    left_h = hankel_points(rlo, N + 1)
    mid_h = hankel_points((rlo + rhi) / 2)
    h = []
    abs2 = []
    for n in range(N + 1):
        change = (Iv((rhi - rlo) / 2) * Iv(left_h[n + 1].absup())).hi
        variation = Iv(-change, change)
        h.append(Cx(mid_h[n].re + variation, mid_h[n].im + variation)[rmap])
        abs2.append(left_h[n].abs2()[rmap])
    return x, y, plane, phase_cos, h, abs2


def pressure_margin(weights, tails, data):
    """Uniform lower bounds on the modulus of native total pressure in each box."""
    x, y, plane, phase_cos, h, abs2 = data
    margin = np.full_like(x.lo, -np.inf)
    for lam, q, t0 in weights:
        center = Cx(Iv(0))
        t2 = tails[2]
        for n in range(N + 1):
            center = center + h[n].timesi(n) * (phase_cos[n] * q[n])
            t2 = t2 + abs2[n] * q[n]
        full_center = plane - (center * Cx(lam, Iv(1))) / 2
        uncertainty = (1 + lam.sqr()).sqrt() * ((t0 * t2).sqrt() + tails[1]) / 2
        margin = np.maximum(margin, (full_center.abs2().sqrt() - uncertainty).lo)
    return margin


def certify():
    verify_constants()
    weights, tails = trace_weights()
    far = far_bound(weights, tails)
    assert far < F(995, 1000)
    length, width = F(RIGHT) - F(LEFT), 2 * F(HEIGHT)
    eigenvalue = RATIONAL_PI[0] ** 2 * min(
        9 / length**2 + 1 / width**2, 1 / length**2 + 4 / width**2
    )
    assert eigenvalue > F(10213, 10000) and TRUE_RADIUS < START <= min(
        -LEFT, RIGHT, HEIGHT
    )
    nr, nt = 64, 64
    ri, ti = np.indices((nr, nt)).reshape(2, -1)
    minimum = 1 - far
    for depth in range(12):
        data = box_data(ri, ti, nr, nt)
        x, y = data[:2]
        inside = (x.lo > LEFT) & (x.hi < RIGHT) & (y.lo > -HEIGHT) & (y.hi < HEIGHT)
        margin = pressure_margin(weights, tails, data)
        certified = (~inside) & (margin > 1 / 1024)
        if np.any(certified):
            minimum = min(minimum, margin[certified].min())
        pending = (~inside) & (~certified)
        print(
            f"level {depth}: {len(ri)} boxes, {inside.sum()} inside, "
            f"{certified.sum()} zero-free, {pending.sum()} subdivided"
        )
        if not np.any(pending):
            break
        ri, ti = ri[pending], ti[pending]
        ri = np.repeat(2 * ri, 4) + np.tile([0, 0, 1, 1], len(ri))
        ti = np.repeat(2 * ti, 4) + np.tile([0, 1, 0, 1], len(ti))
        nr *= 2
        nt *= 2
    else:
        raise AssertionError("unresolved cells remain")
    assert minimum > 1 / 1024
    print(
        f"certified kR = {TRUE_RADIUS}, far |w| < 0.995, "
        "exterior pressure > 1/1024, third rectangle eigenvalue > 1.0213"
    )


if __name__ == "__main__":
    certify()
