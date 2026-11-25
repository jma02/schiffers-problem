"""Enclose the disk far amplitude and its derivative for every angle at j_(0,1)."""

from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Schiffer_Ansh" / "scratchpad"))
from disk_flux_signs import minus, orders, plus, reciprocal_positive, square, times, up


def point(value):
    return value, value


def distance_from_zero(interval):
    return np.maximum(0.0, np.maximum(interval[0], -interval[1]))


def main():
    # J0'=-J1<0 up to 2.41, since J1(x)>=(x/2)(1-x*x/8) there.
    lo = np.array([2.40482555769])
    hi = np.array([2.40482555770])
    assert orders(lo, lo, 1)[0][0][0][0] > 0
    assert orders(hi, hi, 1)[0][0][1][0] < 0

    degree = 12
    modes = orders(lo, hi, degree + 1)
    last_y = modes[degree][1]
    next_y = modes[degree + 1][1]
    assert last_y[1][0] < 0
    assert next_y[1][0] < 2 * last_y[0][0]
    assert 2 * (degree + 1) / hi[0] - 0.5 > 2
    # Y_(degree+s) is negative with magnitude >= 2**s * |Y_degree|.
    # |J_l| <= 1, |T_l| <= 1 and |T_l'| <= l*l on [-1,1].
    tail = up(2 * (degree**2 + 4 * degree + 6) / (-last_y[1][0]))

    grid = np.linspace(-1, 1, 513)  # exact dyadic endpoints
    x = (grid[:-1], grid[1:])
    twice_x = times(point(2.0), x)
    previous_t, current_t = point(1.0), x
    previous_dt, current_dt = point(0.0), point(1.0)
    real, imag = point(0.0), point(0.0)
    derivative_real, derivative_imag = point(0.0), point(0.0)
    for l in range(1, degree + 1):  # the order-zero amplitude vanishes exactly
        j, y = modes[l]
        inv = reciprocal_positive(plus(square(j), square(y)))
        re = times(point(-2.0), times(square(j), inv))
        im = times(point(2.0), times(times(j, y), inv))
        real = plus(real, times(re, current_t))
        imag = plus(imag, times(im, current_t))
        derivative_real = plus(derivative_real, times(re, current_dt))
        derivative_imag = plus(derivative_imag, times(im, current_dt))
        next_t = plus(times(twice_x, current_t), minus(previous_t))
        next_dt = plus(plus(times(point(2.0), current_t), times(twice_x, current_dt)),
                       minus(previous_dt))
        previous_t, current_t = current_t, next_t
        previous_dt, current_dt = current_dt, next_dt

    for name, a, b in (("amplitude", real, imag),
                       ("angular-cosine derivative", derivative_real, derivative_imag)):
        retained = np.maximum(distance_from_zero(a), distance_from_zero(b)).min()
        bound = np.nextafter(retained - tail, -np.inf)
        assert bound > 0.5, (name, bound)
        print(name, "uniform lower bound", bound)
    print("degree", degree, "dyadic cells", len(grid) - 1, "common tail bound", tail)


if __name__ == "__main__":
    main()
