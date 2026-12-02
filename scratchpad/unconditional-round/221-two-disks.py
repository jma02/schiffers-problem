"""Bound a rival's minimum enclosing radius and test the limit of the disk-union count."""

import sys
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
disks = import_module("199-disk-union")
symmetric = import_module("206-independent-disks")

NATIVE = F(237, 100)
RIVAL = F(761, 200)


def check_interval(task):
    native, rival, left, right = task

    def check(lo, hi, depth):
        h = F(1, (8, 14, 22, 32)[depth])
        if depth < 2:
            count = disks.count_interval(native, rival, lo, hi, h)
        else:
            count = symmetric.refined_count(lo, hi, h, small=native, large=rival)
        if count <= 2:
            return 1
        if depth == 3:
            raise ValueError(f"unresolved interval [{lo}, {hi}]")
        pieces = 4 if depth == 0 else 2
        width = (hi - lo) / pieces
        return sum(
            check(lo + j * width, lo + (j + 1) * width, depth + 1)
            for j in range(pieces)
        )

    return check(left, right, 0)


def certify(jobs, native=NATIVE, rival=RIVAL):
    intervals = []
    left = F(0)
    while left < native + rival:
        right = min(left + F(1, 4), native + rival)
        intervals.append((native, rival, left, right))
        left = right
    with ProcessPoolExecutor(jobs) as pool:
        leaves = sum(pool.map(check_interval, intervals))
    print(
        f"Certified {leaves} terminal intervals through separation {native + rival}. "
        f"Every distinct rival has minimum enclosing radius greater than {rival}/k."
    )


def obstruction():
    fem = import_module("207-inner-modes")
    # Place the big disk at zero and the native disk at x=3.45. The point x=2
    # is inside both disks, so every radial sector can be inscribed in either.
    origin = F(2)
    circles = [(-origin, F(763, 200)), (F(69, 20) - origin, F(59, 25))]
    sectors = 48
    rays, reaches = [], []
    for i in range(4 * sectors):
        quadrant, j = divmod(i, sectors)
        x, y = sectors - j, j
        for _ in range(quadrant):
            x, y = -y, x
        rays.append((x, y))
        reach = []
        for center, radius in circles:
            assert abs(center) < radius
            lo, hi = 0, 8 * fem.TICKS
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if (F(x * mid, fem.TICKS) - center) ** 2 + F(
                    y * mid, fem.TICKS
                ) ** 2 <= radius**2:
                    lo = mid
                else:
                    hi = mid
            reach.append(lo)
        reaches.append(reach)
    # Choose one disk for each sector. Each vertex must lie in both
    # neighboring sectors' disks, including those next to the reentrant corners.
    owners = [
        max(range(2), key=lambda j: min(reaches[i][j], reaches[(i + 1) % len(rays)][j]))
        for i in range(len(rays))
    ]
    rim = []
    for i, (x, y) in enumerate(rays):
        scale = min(reaches[i][owners[i]], reaches[i][owners[i - 1]])
        rim.append((scale * x, scale * y))
    nodes, triangles, free, denominator = fem.mesh_from_rim(rim, 40)
    terms = list(fem.local_data(nodes, triangles))
    trials = fem.choose_trials(terms, free, denominator, 3)
    threshold = F(9999, 10000)
    fem.verify(terms, trials, 3, denominator, threshold)
    print(
        f"Three independent trial functions below {threshold} "
        f"on {len(triangles)} inscribed triangles."
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    cases = parser.add_mutually_exclusive_group()
    cases.add_argument(
        "--sharper-rival",
        action="store_true",
        help="use native radius 2.365 and rival radius 3.808",
    )
    cases.add_argument("--obstruction", action="store_true")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.obstruction:
        obstruction()
    elif args.sharper_rival:
        certify(args.jobs, F(473, 200), F(476, 125))
    else:
        certify(args.jobs)
