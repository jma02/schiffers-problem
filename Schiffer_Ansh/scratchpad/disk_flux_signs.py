"""Certify disk flux sign alternations with interval Bessel functions and rational angles."""

from fractions import Fraction
from pathlib import Path
import sys

import numpy as np

for folder in (Path(__file__).parent, *Path(__file__).parents):
    if (folder / "winding_bessel.py").exists():
        sys.path.insert(0, str(folder))
        break
from winding_bessel import bessel


def down(values):
    return np.nextafter(values, -np.inf)


def up(values):
    return np.nextafter(values, np.inf)


def plus(a, b):
    return down(a[0] + b[0]), up(a[1] + b[1])


def minus(a):
    return -a[1], -a[0]


def times(a, b):
    products = [i * j for i in a for j in b]
    return down(np.minimum.reduce(products)), up(np.maximum.reduce(products))


def square(a):
    closest = np.maximum(0, np.maximum(a[0], -a[1]))
    furthest = np.maximum(abs(a[0]), abs(a[1]))
    return np.maximum(0, down(closest**2)), up(furthest**2)


def reciprocal_positive(a):
    assert np.all(a[0] > 0)
    return down(1 / a[1]), up(1 / a[0])


def orders(xlo, xhi, degree):
    j0, y0, j1, y1 = bessel(xlo, xhi)
    orders = [(j0, y0), (j1, y1)]
    for n in range(1, degree):
        factor = down(2 * n / xhi), up(2 * n / xlo)
        orders.append(tuple(plus(times(factor, current), minus(previous))
                            for current, previous in zip(orders[-1], orders[-2])))
    return orders


def check_spectral_cutoffs():
    # Each grid step is shorter than the minimum separation of consecutive
    # zeros for n=0,...,4 on x>=1, by Sturm comparison for sqrt(x) J_n(x).
    # All J_n are positive for 0<x<=1 by their alternating power series.
    for cutoff, max_count in ((3.8125, 1), (5.125, 3), (5.5, 5),
                              (6.359375, 6), (7., 8), (7.0625, 10)):
        nodes = np.append(np.arange(1, cutoff, 0.25), cutoff)
        count = 0
        counts_by_order = []
        for n, (j, _) in enumerate(orders(nodes, nodes, 4)):
            assert np.all((j[0] > 0) | (j[1] < 0))
            signs = j[0] > 0
            changes = np.count_nonzero(signs[1:] != signs[:-1])
            counts_by_order.append(changes)
            count += (2 if n else 1) * changes
            if n == 4:
                assert changes == 0  # first roots increase with angular order
        assert count <= max_count, (cutoff, count, max_count)
        if cutoff in (7., 7.0625):
            assert counts_by_order == [2, 1 if cutoff == 7 else 2, 1, 1, 0]
        print("spectral cutoff", cutoff, "eigenvalues below", count)


def chebyshev_samples(degree):
    # Exact T_n at dyadic arguments cos(theta); each double conversion has
    # absolute error <=2^-53 because the values lie in [-1,1].
    result = []
    for tick in range(513):
        cosine = Fraction(tick - 256, 256)
        row = [Fraction(1), cosine]
        for _ in range(1, degree):
            row.append(2 * cosine * row[-1] - row[-2])
        result.append([float(v) for v in row])
    return np.asarray(result).T.copy()


def coefficients(lo, hi, degree):
    midpoint = (lo + hi) / 2  # all endpoints and midpoints are dyadic
    modes = orders(midpoint, midpoint, degree)
    interval_modes = orders(lo, hi, degree)
    (j0, y0), (j1, y1) = interval_modes[:2]
    norm1 = lambda x: np.maximum(abs(x[0]), abs(x[1]))
    slope0 = (norm1(j1) + norm1(y1)) / plus(square(j0), square(y0))[0]
    re, im, radii = [], [], []
    for n, (j, y) in enumerate(modes):
        inv = reciprocal_positive(plus(square(j), square(y)))
        x = times(j, inv)
        z = times(minus(y), inv)
        for _ in range(n % 4):
            x, z = minus(z), x
        weight = 2 if n else 1
        # The bracket endpoints and weight are binary64. The conservative
        # additive margin below covers rounded midpoint and error arithmetic.
        mids = [weight * (i[0] + i[1]) / 2 for i in (x, z)]
        re.append(mids[0])
        im.append(mids[1])
        # For n>=1, Nicholson's integral implies |H_(n-1)| <= |H_n|.
        # Hence |(1/H_n)'| <= (1+n/x)|1/H_n|. Gronwall bounds its
        # magnitude on this small interval by 2 times the midpoint bound.
        assert (1 + n / min(lo)) * max(hi - lo) < 0.1
        slope = 2 * (1 + n / lo) * (norm1(x) + norm1(z)) if n else slope0
        radii.append(weight * ((x[1] - x[0]) + (z[1] - z[0]) + slope * (hi - lo)))
    last_y, prev_y = interval_modes[-1][1], interval_modes[-2][1]
    assert np.all(prev_y[1] < 0) and np.all(-last_y[1] >= -2 * prev_y[0])
    # |Y_n| grows by >=2 per order, since 2*n/hi - 1/2 >=2.
    assert 2 * degree / max(hi) - 0.5 > 2
    tail = up(2 / -last_y[1])
    center_re, center_im = np.array(re).T, np.array(im).T
    # Both weights of every real phase below have modulus <=1.
    # The combined real/imag and Chebyshev-conversion errors in the length
    # degree+1 dot products are <1e-10 times this coefficient envelope.
    # A complex tail times the phase has real modulus <=sqrt(2) times its size.
    envelope = 1 + np.abs(center_re).sum(axis=1) + np.abs(center_im).sum(axis=1)
    error = 2 * np.sum(radii, axis=0) + 2 * tail + 1e-10 * envelope
    return center_re, center_im, error


def check_signs():
    degree, grid = 24, 4096
    angles = chebyshev_samples(degree)
    phases = [(1, j / 16) for j in range(-16, 17)]
    phases += [(j / 16, 1) for j in range(-15, 16)]
    ranges = [(3.8125, 5.125, 2), (5.125, 5.5, 4),
              (5.5, 6.359375, 5), (6.359375, 7.0625, 7)]
    for xmin, xmax, required in ranges:
        boundaries = np.arange(round(xmin * grid), round(xmax * grid) + 1) / grid
        min_best = 100
        for start in range(0, len(boundaries) - 1, 128):
            lo = boundaries[start : start + 128]
            hi = boundaries[start + 1 : start + 129]
            lo = lo[:len(hi)]
            re, im, error = coefficients(lo, hi, degree)
            re_values, im_values = re @ angles, im @ angles
            best = np.zeros(len(lo), dtype=int)
            for a, b in phases:
                value = a * re_values + b * im_values
                signs = np.where(value > error[:, None], 1,
                                 np.where(value < -error[:, None], -1, 0))
                # Delete uncertain entries, retaining only strict signed tests.
                last_idx = np.maximum.accumulate(
                    np.where(signs != 0, np.arange(signs.shape[1]), 0), axis=1)
                last_sign = np.take_along_axis(signs, last_idx, axis=1)
                changes = np.sum(last_sign[:, :-1] * signs[:, 1:] < 0, axis=1)
                best = np.maximum(best, changes)
                if np.all(best >= required):
                    break
            if np.any(best < required):
                bad = np.where(best < required)[0][0]
                raise AssertionError((lo[bad], hi[bad], best[bad], required, error[bad]))
            min_best = min(min_best, int(best.min()))
        print("angular interval", xmin, xmax, "guaranteed alternations", min_best)


if __name__ == "__main__":
    check_spectral_cutoffs()
    check_signs()
