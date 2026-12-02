"""Reject the seven-mode two-contact column using one native quadrature value."""

from fractions import Fraction as F
from importlib import import_module
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
axial = import_module("200-joint-contacts")
trace = axial.trace
Iv, Cx, const = axial.Iv, axial.Cx, axial.const


def outgoing_box():
    mid, step = F("0.03572207826"), F(1, 10**7)
    high = axial.fixed_coefficients(axial.interval(mid - step, mid + step))
    matrix, rhs = axial.axial_jet_system()
    low = [row[:4] for row in matrix]
    det = axial.determinant(low)
    target = [v - sum((w * b for w, b in zip(row[4:], high)), Cx(Iv(0)))
              for row, v in zip(matrix, rhs)]
    result = []
    for j in range(4):
        replaced = [[target[i] if k == j else low[i][k] for k in range(4)] for i in range(4)]
        result.append(axial.determinant(replaced) / det)
    return result + high


def verify():
    radius = axial.NATIVE
    order = 12
    # Bessel ratios are evaluated before rounding the very small J_n to float.
    ratios = []
    for n in range(2 * order + 1):
        lo, hi = trace.j_interval(n, radius)
        next_lo, next_hi = trace.j_interval(n + 1, radius)
        assert lo > 0 and next_lo > 0
        ratios.append(axial.interval(n - radius * next_hi / lo, n - radius * next_lo / hi))
    assert ratios[0].lo > -32
    coeff = outgoing_box()
    hankel = [Cx(axial.interval(*j), axial.interval(*y))
              for j, y in trace.bessel_rows(radius, len(coeff))]
    f, g, correction = Iv(0), Iv(0), Iv(0)
    rim, increments = [], []
    for n in range(order + 1):
        bessel = axial.interval(*trace.j_interval(n, radius))
        rim_mode = Cx(bessel).timesi(n).im
        increment = Iv(0)
        if n < len(coeff):
            native = coeff[n] * hankel[n]
            rim_mode += native.im
            # At theta=pi/2 the incoming imaginary pressure and derivative vanish.
            factor = (1 if n == 0 else 2) * (1, 0, -1, 0)[n % 4]
            f += factor * native.im
            g += factor * (coeff[n] * (hankel[n] * n - hankel[n + 1] * const(radius))).im
            increment = 2 * coeff[n].re / (axial.interval(*trace.PI) * bessel)
            correction += factor * increment
        rim.append(rim_mode)
        increments.append(increment)
    regular = g - correction
    square_work = Iv(0)
    for n in range(-order, order + 1):
        for m in range(-order, order + 1):
            p = abs(n + m)
            factor = (1, 0, -1, 0)[p % 4]
            square_work += factor * ratios[p] * rim[abs(n)] * rim[abs(m)]

    # |d_{n+m}| <= 32+|n|+|m| <= (32+|n|)(32+|m|).
    # The weighted l1 tail is bounded by twice its first term in each sign.
    first = order + 1
    majorant = (radius / 2)**first / factorial(first)
    assert radius / (2 * (first + 1)) * F(33 + first, 32 + first) < F(1, 2)
    tail = const(4 * (32 + first) * majorant)
    low_norm = sum((Iv(z.mag()) * (32 + n) * (1 if n == 0 else 2)
                    for n, z in enumerate(rim)), Iv(0))
    error = (2 * low_norm + tail) * tail
    numerator = 4 * f * g - 2 * f * regular - square_work - ratios[0] * f.sqr()
    assert f.lo > 2 and (numerator + error).hi < -46
    print(f"Imaginary trace > 2. With both Fourier tails, the quadratic test is in "
          f"[{(numerator - error).lo:.6f}, {(numerator + error).hi:.6f}].")

    # A finite-band version from the Fejer kernel of degree 24 at theta=pi/2.
    weighted = Iv(0)
    degree = 24
    for n in range(-order, order + 1):
        for m in range(-order, order + 1):
            p = abs(n + m)
            weight = const(max(0, 1 - F(p, degree + 1)) * (1, 0, -1, 0)[p % 4])
            term = (ratios[abs(n)] + ratios[abs(m)] - ratios[p] - ratios[0]) * rim[abs(m)]
            weighted += weight * rim[abs(n)] * (term + 4 * increments[abs(m)])
    increment_norm = sum((Iv(z.mag()) * (1 if n == 0 else 2)
                          for n, z in enumerate(increments)), Iv(0))
    weighted_error = 4 * (error + tail * increment_norm)
    assert (weighted + weighted_error).hi < -5
    print(f"The degree-24 weighted test is in "
          f"[{(weighted - weighted_error).lo:.6f}, {(weighted + weighted_error).hi:.6f}].")


if __name__ == "__main__":
    verify()
