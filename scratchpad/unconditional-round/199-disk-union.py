"""Verify a uniform rival-radius obstruction over intervals of center separations."""

import argparse
from fractions import Fraction as F
from importlib import util
from math import ceil, floor, isqrt
from pathlib import Path


spec = util.spec_from_file_location("cut_cells", Path(__file__).with_name("178-cut-cells.py"))
cut_cells = util.module_from_spec(spec)
spec.loader.exec_module(cut_cells)
P = 2**16
SLICES = 16
MOMENT_SCALE = 2 * P**3


def reach(radius_squared, height):
    remaining = radius_squared - height**2
    if remaining <= 0:
        return 0
    integer = isqrt(floor(remaining))
    return integer if integer**2 == remaining else integer + 1


def add_span(stores, j, u, v, x0, x1):
    for i in range(x0 // P, (x1 + P - 1) // P):
        x, y = max(x0 - i * P, 0), min(x1 - i * P, P)
        area = (y - x) * (v - u)
        moment = stores.setdefault((i, j), [0, 0, 0])
        moment[0] += 2 * P * area
        moment[1] += (y + x) * area
        moment[2] += (u + v) * area


def union_moments(small, large, left, right, h):
    """Outward strip rectangles around a disk and a translating disk, in grid ticks."""
    small2, large2 = (small * P / h)**2, (large * P / h)**2
    left, right = floor(left * P / h), ceil(right * P / h)
    stores = {}
    for j in range(-ceil(large / h), ceil(large / h)):
        for l in range(SLICES):
            u = l * P // SLICES
            v = (l + 1) * P // SLICES
            height = max(j * P + u, -j * P - v, 0)
            a = reach(large2, height)
            b = reach(small2, height)
            spans = []
            if a:
                spans.append((-a, a))
            if b:
                spans.append((left - b, right + b))
            spans.sort()
            if len(spans) == 2 and spans[0][1] >= spans[1][0]:
                spans = [(spans[0][0], max(spans[0][1], spans[1][1]))]
            for x0, x1 in spans:
                add_span(stores, j, u, v, x0, x1)
    return stores


def count_moments(moments, h, free_x_ends=None):
    nodes = {p: i for i, p in enumerate(sorted(moments))}
    matrix = [{i: 0} for i in range(len(nodes))]
    denominator = cut_cells.DENOMINATOR
    for x, y in nodes:
        for axis, (dx, dy) in enumerate(((1, 0), (0, 1)), 1):
            edges = [(x, y)]
            if (x - dx, y - dy) not in nodes:
                edges.append((x - dx, y - dy))
            for p in edges:
                q = p[0] + dx, p[1] + dy
                if dx and free_x_ends and (p[0] < free_x_ends[0] or q[0] >= free_x_ends[1]):
                    continue
                near, far = moments.get(p, (0, 0, 0)), moments.get(q, (0, 0, 0))
                theta = near[axis] + far[0] - far[axis]
                assert 0 < theta <= MOMENT_SCALE
                weight = min(16 * denominator, denominator * MOMENT_SCALE // theta)
                ii, jj = nodes.get(p), nodes.get(q)
                if ii is not None:
                    matrix[ii][ii] += weight
                if jj is not None:
                    matrix[jj][jj] += weight
                if ii is not None and jj is not None:
                    assert ii < jj
                    matrix[ii][jj] = -weight
    threshold = h**2 / (1 - h**2 / 9)
    count = cut_cells.grid.shifted_count(matrix, denominator, threshold, h**2 / 1000)
    return count, len(nodes)


def count_interval(small, large, left, right, h):
    assert 0 < small <= large and 0 <= left <= right and 0 < h <= F(1, 2)
    count, cells = count_moments(union_moments(small, large, left, right, h), h)
    print(f"{left} <= center separation <= {right}, h={h}, {cells} cells, count <= {count}", flush=True)
    return count


def certify(small, large, step, h, refine_h=None):
    left = F(0)
    while left < small + large:
        right = min(left + step, small + large)
        if count_interval(small, large, left, right, h) > 2:
            if refine_h is None:
                return False
            substep = (right - left) / 4
            for j in range(4):
                lo = left + j * substep
                if count_interval(small, large, lo, lo + substep, refine_h) > 2:
                    return False
        left = right
    return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=F, default=F(233, 100))
    parser.add_argument("--rival", type=F, default=F(379, 100))
    parser.add_argument("--h", type=F, default=F(1, 8))
    parser.add_argument("--step", type=F, default=F(1, 4))
    parser.add_argument("--refine-h", type=F,
                        help="retry inconclusive intervals in four parts at this smaller mesh size")
    parser.add_argument("--interval", type=F, nargs=2)
    args = parser.parse_args()
    if args.refine_h is not None and (args.interval or not 0 < args.refine_h < args.h):
        parser.error("--refine-h requires a sweep and a positive mesh smaller than --h")
    if args.interval:
        passed = count_interval(args.native, args.rival, *args.interval, args.h) <= 2
    else:
        if args.step <= 0:
            parser.error("step must be positive")
        passed = certify(args.native, args.rival, args.step, args.h, args.refine_h)
    if not passed:
        raise SystemExit("grid did not exclude a third eigenvalue")
