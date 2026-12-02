"""Certify an open set of identifiable far fields using seven measured Fourier coefficients."""

from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
wall = import_module("165-wall-support")
trace, Iv, Cx = wall.trace, wall.Iv, wall.Cx
A, GUARD = F(233, 100), F(383, 100)
DEGREE, ORDER = 3, 16


def near_template_error(distance):
    """Uniform pressure error between the actual wave and the reference's low modes."""
    rows = trace.bessel_rows(A, ORDER)
    mag2 = trace.hankel2_upper(GUARD, ORDER)
    tail = trace.tail_bounds(A, GUARD, ORDER)
    z, h1, h2 = [tail[j, 0] for j in range(3)]
    for n in range(DEGREE + 1, ORDER + 1):
        (_, j_hi), (_, y_hi) = rows[n]
        assert y_hi < 0
        weight = 2 * j_hi / (-y_hi)
        z += weight
        h1 += weight * trace.usqrt(mag2[n])
        h2 += weight * mag2[n]
    pos_s = max(max(F(0), y_hi) / j_lo for (j_lo, _), (_, y_hi) in rows[: DEGREE + 1])
    excess = trace.usqrt(2 * DEGREE + 1) * distance + pos_s * distance**2
    low_norm = trace.usqrt(mag2[0] + 2 * sum(mag2[1 : DEGREE + 1]))
    return distance * low_norm + h1 / 2 + trace.usqrt(h2 * (z / 4 + excess))


def reference_coefficients():
    values = []
    for n, ((jl, jh), (yl, yh)) in enumerate(trace.bessel_rows(A, DEGREE)):
        j = Iv(wall.const(jl).lo, wall.const(jh).hi)
        y = Iv(wall.const(yl).lo, wall.const(yh).hi)
        values.append((-Cx(j) / Cx(j, y)).timesi(n))
    return values


def certify_template():
    # Both radial endpoints and the dyadic radial mesh coordinates are exact binary64.
    lo, hi = 245 / 64, 133 / 16
    coeffs = reference_coefficients()
    deriv = [wall.const(trace.usqrt(s)) for s in trace.hankel2_upper(F(lo), DEGREE + 1)]
    nr, nt = 16, 32
    ri, ti = np.indices((nr, nt)).reshape(2, -1)
    bound = F(21, 250)
    for depth in range(12):
        radial_ids, ir = np.unique(ri, return_inverse=True)
        angular_ids, it = np.unique(ti, return_inverse=True)
        r0 = lo + (hi - lo) * radial_ids / nr
        r1 = lo + (hi - lo) * (radial_ids + 1) / nr
        r = Iv(r0, r1)[ir]
        theta = Iv(
            (wall.PI * (angular_ids / nt)).lo, (wall.PI * ((angular_ids + 1) / nt)).hi
        )
        _, ct = wall.trig(theta)
        sp, cp = wall.trig(r * ct[it])
        total = Cx(cp, sp)
        modes = wall.hankel((r0 + r1) / 2, DEGREE)
        for n, (mode, b) in enumerate(zip(modes, coeffs)):
            # The recurrence gives |H_n'| <= |H_{n+1}|, also for n=0.
            error = (deriv[n + 1] * ((hi - lo) / (2 * nr))).hi
            spread = Iv(-error, error)
            h = Cx(mode.re + spread, mode.im + spread)[ir]
            _, parity = wall.trig(n * theta)
            total += h * b * parity[it] * (1 if n == 0 else 2)
        bad = ~(total.abs2().lo > wall.const(bound * bound).hi)
        print(f"Reference level {depth}: {len(ri)} boxes, {int(bad.sum())} unresolved.")
        if not np.any(bad):
            return
        ri = 2 * np.repeat(ri[bad], 4) + np.tile([0, 0, 1, 1], bad.sum())
        ti = 2 * np.repeat(ti[bad], 4) + np.tile([0, 1, 0, 1], bad.sum())
        nr *= 2
        nt *= 2
    raise RuntimeError("unresolved reference boxes")


if __name__ == "__main__":
    trace.verify_constants()
    distance = F(3, 200)
    error = near_template_error(distance)
    assert error < F(83, 1000)
    certify_template()
    print("Seven-mode distance <= 3/200 gives pressure > 1/1000 on the tested annulus.")
