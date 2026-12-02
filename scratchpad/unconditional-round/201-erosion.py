"""Upper Dirichlet count in the seven-support 2.33 enclosure with a known native disk removed."""

import argparse
from fractions import Fraction as F
from importlib import util
from math import ceil, floor, isqrt
from pathlib import Path

spec = util.spec_from_file_location("grid", Path(__file__).with_name("199-disk-union.py"))
grid = util.module_from_spec(spec)
spec.loader.exec_module(grid)
FACETS = [(1, 0, F(61, 8))] + [
    (x, sign, c)
    for x, c in [(F(1, 4), F(83, 16)), (-F(3, 16), F(73, 16)),
                 (F(1, 8), F(77, 16)), (-F(3, 8), F(77, 16)),
                 (-F(1), F(57, 8)), (-F(3, 2), F(77, 8))]
    for sign in (-1, 1)
]


def erosion_moments(radius, center_x, center_y, h):
    p = grid.P
    cx, cy = center_x * p / h, center_y * p / h
    radius_squared = (radius * p / h)**2
    moments = {}
    scale_cuts = [(F(x), F(y), c * p / h) for x, y, c in FACETS]
    # The previous certified seven supports give |x|,|y| < 9.
    bound = ceil(9 / h)
    for j in range(-bound, bound):
        for l in range(grid.SLICES):
            u, v = l * p // grid.SLICES, (l + 1) * p // grid.SLICES
            lo, hi = j * p + u, j * p + v
            left, right = -bound * p, bound * p
            for x, y, c in scale_cuts:
                cutoff = (c - min(y * lo, y * hi)) / x
                if x > 0:
                    right = min(right, ceil(cutoff))
                else:
                    left = max(left, floor(cutoff))
            if left >= right:
                continue
            disk_value = radius_squared - max(abs(lo - cy), abs(hi - cy))**2
            if disk_value <= 0:
                grid.add_span(moments, j, u, v, left, right)
                continue
            size = isqrt(floor(disk_value))
            inner_left, inner_right = ceil(cx - size), floor(cx + size)
            if inner_left >= inner_right:
                grid.add_span(moments, j, u, v, left, right)
                continue
            if left < inner_left:
                grid.add_span(moments, j, u, v, left, min(right, inner_left))
            if inner_right < right:
                grid.add_span(moments, j, u, v, max(left, inner_right), right)
    return moments


def count(radius, x, y, h):
    assert radius > 0 and 0 < h <= F(1, 2)
    result, cells = grid.count_moments(erosion_moments(radius, x, y, h), h)
    print(f"radius {radius}, center ({x},{y}), mesh {h}: {cells} cells, count <= {result}", flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--radius", type=F, default=F(9, 4))
    parser.add_argument("--x", type=F, default=F(0))
    parser.add_argument("--y", type=F, default=F(0))
    parser.add_argument("--h", type=F, default=F(1, 9))
    args = parser.parse_args()
    if count(args.radius, args.x, args.y, args.h) > 2:
        raise SystemExit("grid did not eliminate the third mode")
