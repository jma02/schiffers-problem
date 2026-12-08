"""Bound the number of Dirichlet modes in three possible candidate disks."""

from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from importlib import import_module
from itertools import product
from math import ceil, floor
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
disks = import_module("199-disk-union")
grid = import_module("205-symmetric-count")
RADIUS = F(27, 8)
DIST_LO = F(39, 8)
DIST_HI = F(49, 8)


def swept_moments(rectangles, h):
    """Union of the disks swept as each center ranges over its own rectangle."""
    scale = disks.P / h
    centers = [(floor(x0*scale), ceil(x1*scale), floor(y0*scale), ceil(y1*scale))
               for x0, x1, y0, y1 in rectangles]
    radius = RADIUS*scale
    cells = {}
    for j in range(floor((min(c[2] for c in centers)-radius) / disks.P),
                   ceil((max(c[3] for c in centers)+radius) / disks.P)):
        for strip in range(disks.SLICES):
            u = strip * disks.P // disks.SLICES
            v = (strip+1) * disks.P // disks.SLICES
            y0, y1 = j*disks.P+u, j*disks.P+v
            spans = []
            for a, b, c, d in centers:
                reach = disks.reach(radius**2, max(0, c-y1, y0-d))
                if reach:
                    spans.append((a-reach, b+reach))
            merged = []
            for l, r in sorted(spans):
                if merged and l <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], r))
                else:
                    merged.append((l, r))
            for l, r in merged:
                disks.add_span(cells, j, u, v, l, r)
    return cells


def full_count(rectangles, h):
    moments = swept_moments(rectangles, h)
    # Translate the entire grid at least one empty row above the artificial
    # axis. Every exterior Dirichlet edge is then present, with no seam.
    bottom = min(y for x, y in moments)
    weights = {(x, y-bottom+1): tuple(F(v, disks.MOMENT_SCALE) for v in row)
               for (x, y), row in moments.items()}
    matrix, seam = grid.upper_system(weights, h, F(1))
    assert not seam
    return grid.fitted.inertia_bound(matrix, grid.SAFETY)


def endpoints(a, b):
    middle = (a+b)/2
    return ((a, middle), (middle, b))


def visit(box, level, leaves):
    (d0,d1), (x0,x1), (y0,y1) = box
    # Longest side d joins (-d/2,0) and (d/2,0), with the third center in
    # the first quadrant. The two remaining distances must be in [DIST_LO,d].
    assert x1 < d0/2
    if (d1/2-x0)**2 + y1*y1 < DIST_LO**2 or (d0/2+x0)**2 + y0*y0 > d1*d1:
        leaves["geometry"] += 1
        return
    centers = ((-d1/2, -d0/2, 0, 0), (d0/2, d1/2, 0, 0), (x0,x1,y0,y1))
    h = F(1, (8, 9, 12, 16, 20)[level])
    upper = full_count(centers, h)
    if upper <= 5:
        leaves[(level,upper)] += 1
        return
    assert level < 4, (box, upper)
    for child in product(*(endpoints(*interval) for interval in box)):
        visit(child, level+1, leaves)


def verify_pair_band():
    pair = import_module("322-equal-disks")
    step = F(1, 8)
    for i in range(54):
        lo, hi = i*step, (i+1)*step
        if lo >= DIST_LO and hi <= DIST_HI:
            continue
        assert sum(pair.centerline_counts(RADIUS, lo, hi, F(1, 8))) <= 2, (lo, hi)
    assert 54*step == 2*RADIUS
    assert RADIUS**2 - (DIST_LO/2)**2 < F(2367,1000)**2
    print("Every possible pair has separation strictly between 39/8 and 49/8.", flush=True)


def subtree(task):
    box, level = task
    leaves = Counter()
    visit(box, level, leaves)
    print(f"Subtree {box}: {dict(leaves)}", flush=True)
    return leaves


def main(jobs):
    # Subtracting the two squared side lengths gives 2 d x.
    xmax = (DIST_HI**2-DIST_LO**2)/(2*DIST_LO)
    ymin, ymax = F(15, 4), F(43, 8)
    assert DIST_LO**2-(DIST_HI/2)**2 > ymin*ymin
    assert 3*DIST_HI**2/4 < ymax*ymax
    box = ((DIST_LO,DIST_HI), (0,xmax), (ymin,ymax))
    tasks = [(child, 1) for child in product(*(endpoints(*interval) for interval in box))]
    with ProcessPoolExecutor(jobs) as pool:
        leaves = sum(pool.map(subtree, tasks), Counter())
    print(f"Verified terminal boxes {dict(leaves)}.", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    assert args.jobs > 0
    verify_pair_band()
    main(args.jobs)
