"""Verify the semicircle sign budget for every real phase at the second dipole."""

from pathlib import Path
import sys

import numpy as np


reference = Path(__file__).resolve().parents[1] / "Schiffer_Ansh" / "scratchpad"
sys.path.insert(0, str(reference))
from disk_flux_signs import chebyshev_samples, coefficients, orders


def changes_for_both_endpoints(left, right, error):
    good = np.where(np.minimum(left, right) > error, 1,
                    np.where(np.maximum(left, right) < -error, -1, 0))
    signs = good[good != 0]
    return int(np.count_nonzero(signs[:-1] * signs[1:] < 0))


def main():
    lo = np.array([7 + 63 / 4096])
    hi = np.array([7 + 64 / 4096])
    assert orders(lo, lo, 1)[1][0][1][0] < 0
    assert orders(hi, hi, 1)[1][0][0][0] > 0
    degree = 24
    real, imag, errors = coefficients(lo, hi, degree)
    samples = chebyshev_samples(degree)
    re = (real @ samples)[0]
    im = (imag @ samples)[0]
    # All endpoints of the two projective charts are exact dyadic numbers.
    # Each projection has affine dependence on the chart coordinate.
    error = float(errors[0]) + 1e-9
    bounds = []
    for base, slope in ((re, im), (im, re)):
        for j in range(-128, 128):
            left = base + (j / 128) * slope
            right = base + ((j + 1) / 128) * slope
            bounds.append(changes_for_both_endpoints(left, right, error))
    assert min(bounds) >= 6, min(bounds)
    assert max(bounds) >= 7, max(bounds)
    print("wavenumber enclosure", float(lo[0]), float(hi[0]))
    print("phase cells", len(bounds), "minimum", min(bounds), "maximum", max(bounds))


if __name__ == "__main__":
    main()
