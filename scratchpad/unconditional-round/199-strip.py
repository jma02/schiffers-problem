"""Spectral count in the central mixed-boundary slab of a strip plus native disk."""

import argparse
from fractions import Fraction as F
from importlib import util
from math import ceil, floor
from pathlib import Path

spec = util.spec_from_file_location("sweep", Path(__file__).with_name("199-disk-union.py"))
sweep = util.module_from_spec(spec)
spec.loader.exec_module(sweep)


def count_interval(radius, width, left, right, h):
    assert 0 < radius and 0 < width and 0 <= left <= right and 0 < h <= F(1, 2)
    p = sweep.P
    columns = ceil(radius / h)
    radius2 = (radius * p / h)**2
    bottom = floor((left - width / 2) * p / h)
    top = ceil((right + width / 2) * p / h)
    moments = {}
    for j in range(min(-columns, bottom // p), max(columns, -(-top // p))):
        for l in range(sweep.SLICES):
            u, v = l * p // sweep.SLICES, (l + 1) * p // sweep.SLICES
            height = max(j * p + u, -j * p - v, 0)
            a = sweep.reach(radius2, height)
            if j * p + v > bottom and j * p + u < top:
                a = columns * p
            if a:
                sweep.add_span(moments, j, u, v, -a, a)
    count, cells = sweep.count_moments(moments, h, (-columns, columns))
    print(f"{left} <= strip center offset <= {right}, h={h}, {cells} cells, count <= {count}", flush=True)
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=F, default=F(233, 100))
    parser.add_argument("--width", type=F, default=F(13, 4))
    parser.add_argument("--h", type=F, default=F(1, 7))
    parser.add_argument("--step", type=F, default=F(1, 4))
    args = parser.parse_args()
    if args.step <= 0:
        parser.error("step must be positive")
    left = F(0)
    while left < args.native + args.width / 2:
        right = min(left + args.step, args.native + args.width / 2)
        if count_interval(args.native, args.width, left, right, args.h) > 2:
            raise SystemExit("grid did not exclude a third eigenvalue")
        left = right
