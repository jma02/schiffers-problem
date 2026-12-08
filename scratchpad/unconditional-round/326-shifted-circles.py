"""Verify the two circle tests for an unrestricted rival at true planar radius 2.368."""

from fractions import Fraction as F
from importlib import import_module
from math import factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
wall = import_module("325-list-two").wall
erosion = import_module("201-erosion")
rows = wall.previous.base.reflected(wall.FACETS)
polygon = [(F(x), F(y), height * F(33, 32)) for x, y, height in rows]
true_radius = F(296, 125)


def check_ball_bound():
    # For t=x²/4, J_1(x)/x decreases while J_2(x)>0.
    # The normalized J_2 series is bounded below by 1-t/3+t²/24-t³/360.
    # Its derivative -(t²-10t+40)/120 is negative everywhere.
    t = F(383, 100)**2 / 4
    assert 1 - t / 3 + t**2 / 24 - t**3 / 360 > 0
    # The odd partial sum bounds 2 J_1(3.83)/3.83 from below.
    assert sum((-t)**n / (factorial(n) * factorial(n + 1)) for n in range(10)) > 0
    assert t < 4   # the alternating tails decrease in both bounds


def check_circle(center, radius, mesh, scale, expected):
    x, y = center
    assert radius > true_radius
    assert x*x + y*y < (radius - true_radius)**2
    assert any(height - u*x - v*y < 0 or
               (height - u*x - v*y)**2 < radius**2 * (u*u + v*v)
               for u, v, height in polygon)
    erosion.FACETS = [(u, v, height * scale) for u, v, height in polygon]
    corners = wall.spectrum.fitted.polygon_vertices(erosion.FACETS)
    assert all(u != 0 for u, _, _ in erosion.FACETS)
    assert all(max(abs(cx), abs(cy)) < 9 for cx, cy in corners)
    moments = erosion.erosion_moments(scale * radius, scale * x, scale * y, mesh)
    count = erosion.grid.count_moments(moments, mesh)
    assert count == expected
    print(f"Center {center}, radius {radius}, threshold {scale**2}: {count}", flush=True)


def check_nine_coefficients():
    """Bound the truncated reference disk field on the radius-3.81 observation circle."""
    import numpy as np

    disk = import_module("203-disk-pattern")
    disk.A, disk.GUARD, disk.DEGREE = true_radius, F(5, 2), 4
    assert disk.near_template_error(F(1, 1000)) < F(8, 125)
    reference = disk.reference_coefficients()
    lib = disk.wall
    Iv, Cx = lib.Iv, lib.Cx
    derivative = [lib.const(disk.trace.usqrt(s))
                  for s in disk.trace.hankel2_upper(disk.GUARD, disk.DEGREE + 1)]
    # The radius intervals are clipped using the exact center-distance bound above.
    cells = np.arange(256)
    samples = 0
    for level in range(9):
        n = 256 * 2**level
        t = lib.PI * Iv(2*cells/n, 2*(cells+1)/n)
        sine, cosine = lib.trig(t)
        x = lib.const(F(3, 8)) + lib.const(F(381, 100))*cosine
        y = lib.const(F(5, 4)) + lib.const(F(381, 100))*sine
        r = (x.sqr() + y.sqr()).sqrt()
        r = Iv(np.maximum(r.lo, 2.5), r.hi)
        mid = r.mid()
        halfwidth = (r - Iv(mid)).mag()
        radial = lib.hankel(mid, disk.DEGREE)
        sin_x, cos_x = lib.trig(x)
        total = Cx(cos_x, sin_x)
        direction = Cx(x/r, y/r)
        angular = Cx(Iv(1))
        for order, coefficient in enumerate(reference):
            spread = (derivative[order + 1] * Iv(halfwidth)).hi
            widen = Iv(-spread, spread)
            mode = Cx(radial[order].re + widen, radial[order].im + widen)
            total += mode * coefficient * angular.re * (2 if order else 1)
            angular = angular * direction
        certified = total.abs2().lo > lib.const(F(7, 100)**2).hi
        unresolved = cells[~certified]
        samples += len(cells)
        if not len(unresolved):
            print(f"Nine coefficients: reference modulus > 0.070, error < 0.064 "
                  f"on {samples} tested arcs through depth {level}.", flush=True)
            return
        cells = np.sort(np.concatenate((2*unresolved, 2*unresolved+1)))
    raise RuntimeError("reference circle retained unresolved arcs")


if __name__ == "__main__":
    check_ball_bound()
    # Individual inner and outer domains have at most two modes each.
    check_circle((-F(9, 20), F(6, 5)), F(3651, 1000), F(1, 10), F(1), (2, 8066))
    # Both sides of this circle together have at most two modes through scale².
    radius, scale = F(381, 100), F(201, 200)
    assert radius * scale < F(383, 100)
    center = (F(3, 8), F(5, 4))
    assert sum(v*v for v in center) < (radius - F(5, 2))**2
    check_circle(center, radius, F(1, 12), scale, (1, 11101))
    band = import_module("325-opposed-band")
    band.check_band()
    check_nine_coefficients()
    # q>=295*ln(2)>200 for the logarithmic cutoff; e<11/4.
    assert F(295)*2*(F(1, 3)+F(1, 81)) > 200
    assert (1 + F(11, 4)/400) / (1 - F(11, 4)/(4*32**2)) < scale**2
