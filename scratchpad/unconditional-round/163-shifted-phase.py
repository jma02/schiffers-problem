"""Rigorous single-plane disk enclosure. Run with Python and mpmath 1.3.

All transcendental values and all finite bounds use outward interval arithmetic.
The four coordinates of each box are exact rationals. No scattering simulation.
"""

from fractions import Fraction as F
from pathlib import Path
import sys
from functools import lru_cache
from mpmath import iv

iv.dps = 58
Q = iv.mpf
X, SHIFT, RADIUS, FAR = F("1.175"), F("2.38"), F("3.8315"), F(8)
ANCHOR = RADIUS - SHIFT
ORDER = 18
CENTER_MODES = 6
LAMBDAS = (F(3, 5), F(2))
I = iv.mpc(0, 1)


def point(f):
    return Q(f.numerator) / f.denominator


def box(lo, hi):
    return Q([point(lo).a, point(hi).b])


@lru_cache(None)
def cylindrical(r):
    """Enclose the outgoing H_n(r) through ORDER+1 at one rational point."""
    x = point(r) / 2
    assert 0 < x and x <= 4
    values = []
    for n in (0, 1):
        term = x**n
        regular, weighted, harmonic = Q(0), Q(0), Q(0)
        for m in range(56):
            regular += term
            weighted += term * (2 * harmonic + (Q(1) / (m + 1) if n else 0))
            harmonic += Q(1) / (m + 1)
            term *= -(x**2) / ((m + 1) * (m + n + 1))
        regular += Q([-2, 2]) * abs(term)
        weighted += Q([-300, 300]) * abs(term)
        singular = (
            2 * (iv.log(x) + iv.euler) * regular - weighted - (1 / x if n else 0)
        ) / iv.pi
        values.append(iv.mpc(regular, singular))
    for n in range(1, ORDER + 1):
        values.append(n / x * values[-1] - values[-2])
    return values


source = cylindrical(X)
anchor = point(ANCHOR)
x = point(X)
weights = {}
for lam in LAMBDAS:
    l = point(lam)
    qs = [z.real / (l * z.real - z.imag) for z in source[: ORDER + 1]]
    assert all(q > 0 for q in qs)
    assert -source[ORDER].imag > -source[ORDER - 1].imag > 0
    slope = 1 + l * source[ORDER].real / (-source[ORDER].imag)
    small = slope * x / (2 * ORDER * (2 * ORDER / x - 1))
    large = slope * x * (2 / anchor + Q(1) / ORDER) ** 2 / (2 * (2 / x - Q(1) / ORDER))
    assert small < Q(".002") and large < Q(".8")
    assert iv.sqrt(small * large) < Q(".04")
    weights[lam] = [q * (1 if n == 0 else 2) for n, q in enumerate(qs)]


@lru_cache(None)
def radial(lam, lo, hi):
    """Center coefficients on a complete radial slab, and an upper disk radius."""
    weights_l = weights[lam]
    l = point(lam)
    factor = abs((l + I) / 2)
    left = cylindrical(lo)
    bounds = [abs(z).b for z in left]
    # Far field modes all decrease in radius. Three geometric remainders.
    mass = sum(weights_l) + weights_l[-1] * Q(".002") / Q(".998")
    square = [w * m * m for w, m in zip(weights_l, bounds)]
    energy = sum(square) + square[-1] * 4
    rr = factor * iv.sqrt(mass * energy)
    linear = [w * m for w, m in zip(weights_l, bounds)]
    error = factor * (sum(linear[CENTER_MODES + 1 :]) + linear[-1] / 24)
    midpoint = cylindrical((lo + hi) / 2)
    width = point((hi - lo) / 2)
    coefficients = []
    for n in range(CENTER_MODES + 1):
        derivative = (bounds[abs(n - 1)] + bounds[n + 1]) / 2
        delta = Q([-1, 1]) * width * derivative
        h = midpoint[n] + iv.mpc(delta, delta)
        coefficients.append((l + I) / 2 * I**n * weights_l[n] * h)
    return coefficients, (rr + error).b


def tests(lo, hi, c0, c1):
    angles = box(c0, c1)
    rc = box(lo, hi) * angles
    incident = iv.mpc(iv.cos(rc), iv.sin(rc))
    t = [Q(1), point((c0 + c1) / 2)]
    for n in range(2, CENTER_MODES + 1):
        t.append(2 * t[1] * t[-1] - t[-2])
    for n in range(1, CENTER_MODES + 1):
        spread = point((c1 - c0) / 2) * n * n
        t[n] = Q([max(-1, (t[n] - spread).a), min(1, (t[n] + spread).b)])
    for lam in LAMBDAS if hi < 3 else reversed(LAMBDAS):
        coef, allowance = radial(lam, lo, hi)
        center = sum(z * u for z, u in zip(coef, t))
        if abs(incident - center).a > allowance + Q(".0001"):
            return True
    return False


def verify():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from quantitative_m2_cert import verify_spectral_radius

    verify_spectral_radius(RADIUS)
    # For r>=FAR, use absolute values of all center modes at r=FAR.
    co, rad = radial(F(2), FAR, FAR)
    assert sum(abs(z) for z in co) + rad < Q(".99")
    todo = [(ANCHOR, FAR, F(-1), F(1), 0)]
    checked = skipped = maximum_depth = 0
    while todo:
        lo, hi, c0, c1, depth = todo.pop()
        cap = (hi**2 + SHIFT**2 - RADIUS**2) / (2 * hi * SHIFT)
        if c0 > cap:
            skipped += 1
            continue
        c1 = min(c1, cap)
        if tests(lo, hi, c0, c1):
            checked += 1
            maximum_depth = max(maximum_depth, depth)
            continue
        if depth >= 36:
            raise ArithmeticError((lo, hi, c0, c1))
        # Bisect the coordinate with larger variation in the incident phase.
        if hi - lo >= (hi + lo) / 2 * (c1 - c0):
            mid = (lo + hi) / 2
            todo.extend([(lo, mid, c0, c1, depth + 1), (mid, hi, c0, c1, depth + 1)])
        else:
            mid = (c0 + c1) / 2
            todo.extend([(lo, hi, c0, mid, depth + 1), (lo, hi, mid, c1, depth + 1)])
    print(
        f"{checked} verified boxes, {skipped} boxes inside the guard discarded, depth {maximum_depth}"
    )
    print("Every total pressure modulus exceeds 0.0001 outside the shifted disk.")


if __name__ == "__main__":
    verify()
