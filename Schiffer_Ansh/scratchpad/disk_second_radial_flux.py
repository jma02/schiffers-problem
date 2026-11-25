"""Certify a cyclic projective variation bound at the second radial disk root."""

from fractions import Fraction

import numpy as np

from disk_flux_signs import (chebyshev_samples, coefficients, down, minus,
                             plus, square, times, up)
from winding_bessel import bessel


def check():
    lo = 23708554955 / 2**32
    hi = 23708554956 / 2**32
    # This interval is between the first and third J_0 roots. The older
    # disk sign verifier counts exactly one order-zero root through 5.5
    # and two through 6.359375.
    nodes = np.array([lo, hi])
    j0_lo, j0_hi = bessel(nodes, nodes)[0]
    assert j0_hi[0] < 0 < j0_lo[1]

    # The existing coefficient routine encloses the Bessel tail, the
    # coefficient interval errors, and roundoff in these matrix products.
    degree = 24
    re, im, errors = coefficients(np.array([lo]), np.array([hi]), degree)
    basis = chebyshev_samples(degree)[:, ::8]
    x = (re @ basis)[0]
    y = (im @ basis)[0]
    rx = down(x-errors[0]), up(x+errors[0])
    ry = down(y-errors[0]), up(y+errors[0])
    norm_sq = plus(square(rx), square(ry))
    assert len(x) == 65 and np.all(norm_sq[0] > 0)

    def adjacent(interval):
        left = interval[0][:-1], interval[1][:-1]
        right = interval[0][1:], interval[1][1:]
        return left, right

    x0, x1 = adjacent(rx)
    y0, y1 = adjacent(ry)
    det = plus(times(x0, y1), minus(times(y0, x1)))
    abs_det_lo = np.maximum(0, np.maximum(det[0], -det[1]))
    norm_hi = up(np.sqrt(norm_sq[1]))
    sine_lo = down(abs_det_lo / up(norm_hi[:-1] * norm_hi[1:]))
    # Each sine is at most the smaller angle between the two lines.
    # The reflected half of the circle contributes the same length.
    summed = 2 * sum(Fraction(value) for value in sine_lo)
    assert summed > 26  # 26 > 8*pi
    print("Full-circle projective variation >", f"{int(1000*summed)}/1000")


if __name__ == "__main__":
    check()
