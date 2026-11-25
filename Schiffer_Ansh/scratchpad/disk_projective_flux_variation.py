"""Certified variation of the incoming-plane-wave disk conormal at j_(1,1)."""

from fractions import Fraction

import numpy as np

from disk_flux_signs import (down, minus, orders, plus, reciprocal_positive,
                             square, times, up)
from winding_bessel import bessel


def coefficient_rectangles():
    # The endpoints and the grid from 1 to the lower endpoint are dyadic.
    lo, hi = 16457051829 / 2**32, 16457051830 / 2**32
    nodes = np.array([1., 2., 3., lo, hi - 2**-40, hi])
    j1 = bessel(nodes, nodes)[2]
    assert np.all(j1[0][:4] > 0) and np.all(j1[1][4:] < 0)
    # J_1>0 on (0,1] by its alternating series. Consecutive positive
    # zeros are at least pi apart by Sturm comparison for sqrt(x) J_1.
    degree = 24
    modes = orders(lo, hi, degree)
    h0_abs2 = plus(square(modes[0][0]), square(modes[0][1]))
    h1_abs2 = plus(square(modes[1][0]), square(modes[1][1]))
    assert Fraction(hi)**2 * Fraction(h1_abs2[1]) < 25 * Fraction(h0_abs2[0])
    coefficients = []
    for n, (j, y) in enumerate(modes):
        inv = reciprocal_positive(plus(square(j), square(y)))
        re, im = times(j, inv), times(minus(y), inv)
        for _ in range(n % 4):
            re, im = minus(im), re
        weight = (2., 2.) if n else (1., 1.)
        coefficients.append((times(weight, re), times(weight, im)))
    # With Y_(N-1),Y_N<0 and |Y_N|>=2|Y_(N-1)|, the recurrence
    # propagates doubling since 2n/x-1/2>2. Sum 2/|Y_n| for n>N.
    last_y, prev_y = modes[-1][1], modes[-2][1]
    assert prev_y[1] < 0 and -last_y[1] >= -2 * prev_y[0]
    assert 2 * degree / hi - .5 > 2
    return coefficients, up(2 / -last_y[1])


def chebyshev_trace(cosines, coefficients):
    # Evaluate the two real components of the truncated normalized flux.
    one = np.ones_like(cosines)
    t_prev, t = (one, one), (cosines, cosines)
    twice_cos = (2 * cosines, 2 * cosines)
    values = [times(c, t_prev) for c in coefficients[0]]
    for pair in coefficients[1:]:
        values = [plus(v, times(c, t)) for v, c in zip(values, pair)]
        t_prev, t = t, plus(times(twice_cos, t), minus(t_prev))
    return values


def norm_bounds(re, im):
    lo, hi = plus(square(re), square(im))
    return down(np.sqrt(np.maximum(0, lo))), up(np.sqrt(hi))


def projective_speed_bound(coefficients, tail):
    """Enclose |Im(Q'/Q)| across the angular circle, with Q' an angular derivative."""
    degree = len(coefficients) - 1
    grid = 65536
    # t=tan(theta/2) covers the first quadrant. Its reflection covers the
    # second, and Q(-theta)=Q(theta) covers the second half of the circle.
    t = np.arange(grid + 1) / grid
    one = (np.ones_like(t), np.ones_like(t))
    squared_t = square((t, t))
    inv = reciprocal_positive(plus(one, squared_t))
    cos_pos = times(plus(one, minus(squared_t)), inv)
    sin_pos = times((2*t, 2*t), inv)
    zero = (np.zeros_like(t), np.zeros_like(t))
    envelopes = [sum(max(Fraction(-lo), Fraction(hi)) for lo, hi in pair)
                 for pair in coefficients]
    slope = sum(n * bound for n, bound in enumerate(envelopes))
    curvature = sum(n*n * bound for n, bound in enumerate(envelopes))
    # Uniform magnitude and chord-Lipschitz constant for Q. Each mode
    # cos(n*theta) changes by at most n times the original chord distance.
    assert sum(envelopes) + Fraction(tail) < 28
    assert slope + (degree + 2) * Fraction(tail) < 76
    # Sum of n² against the geometric tail weights, with mean excess 2
    # and mean squared excess 6 under weights 2**(-j), j>=1.
    assert curvature + (degree**2 + 4*degree + 6) * Fraction(tail) < 400
    # On each angular half-step |delta theta|<=1/grid. The tail is
    # bounded by a geometric series with ratio 1/2 starting beyond degree,
    # so the differentiated tail is bounded by (degree+2)*tail.
    q_error = up(float(slope / grid + Fraction(tail)))
    dq_error = up(float(curvature / grid + (degree + 2) * Fraction(tail)))
    maximum = 0.
    for cosine in (cos_pos, minus(cos_pos)):
        cos_n, sin_n = one, zero
        q = [zero, zero]
        dq = [zero, zero]
        for n, pair in enumerate(coefficients):
            derivative = times((-float(n), -float(n)), sin_n)
            q = [plus(s, times(c, cos_n)) for s, c in zip(q, pair)]
            dq = [plus(s, times(c, derivative)) for s, c in zip(dq, pair)]
            cos_n, sin_n = (plus(times(cos_n, cosine), minus(times(sin_n, sin_pos))),
                            plus(times(sin_n, cosine), times(cos_n, sin_pos)))
        re, im = [plus(v, (-q_error, q_error)) for v in q]
        dre, dim = [plus(v, (-dq_error, dq_error)) for v in dq]
        determinant = plus(times(re, dim), minus(times(im, dre)))
        speed = times(determinant, reciprocal_positive(plus(square(re), square(im))))
        maximum = max(maximum, np.max(-speed[0]), np.max(speed[1]))
    assert maximum < 10
    return maximum


def check():
    coefficients, tail = coefficient_rectangles()
    # Every cosine in [-1,1] is within 1/grid of a mesh point.
    grid = 4096
    cosines = np.arange(-grid, grid + 1, 2) / grid
    polynomial = chebyshev_trace(cosines, coefficients)
    norm_lo = norm_bounds(*polynomial)[0].min()
    # |T_n'|<=n^2. Bound the truncated derivative only; the tail bound
    # itself is uniform on [-1,1], so no tail differentiation is needed.
    derivative = sum(n*n * sum(max(Fraction(-lower), Fraction(upper))
                               for lower, upper in pair)
                     for n, pair in enumerate(coefficients))
    everywhere = Fraction(norm_lo) - derivative / grid - Fraction(tail)
    assert everywhere > Fraction(113, 1000)

    # Reflection traverses the same projective curve backwards. Use 33
    # distinct half-circle samples with cos(theta)=-1+j/16, 0<=j<=32.
    re, im = [plus((a[::grid//32], b[::grid//32]), (-tail, tail))
              for a, b in polynomial]
    norms_lo, norms_hi = norm_bounds(re, im)
    assert np.all(norms_lo > 0)
    first = lambda x: (x[0][:-1], x[1][:-1])
    second = lambda x: (x[0][1:], x[1][1:])
    det = plus(times(first(re), second(im)), minus(times(first(im), second(re))))
    det_abs_lo = np.maximum(0, np.maximum(det[0], -det[1]))
    # sin(d) = |det|/(|q_i||q_{i+1}|) <= d for d in [0,pi/2].
    sin_lo = down(det_abs_lo / up(norms_hi[:-1] * norms_hi[1:]))
    full_sum = 2 * sum(Fraction(value) for value in sin_lo)
    assert full_sum > Fraction(22341, 1000)
    print("Global |q| >", f"{int(1000 * everywhere)}/1000")
    print("Full-circle sum of projective distances >", f"{int(1000 * full_sum)}/1000")
    speed = projective_speed_bound(coefficients, tail)
    assert speed < 9.848
    print("Global angular projective speed <", f"{int(1000 * speed) + 1}/1000")


if __name__ == "__main__":
    check()
