"""Bound the fifth Dirichlet eigenvalue for every separation of two enclosing disks."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
disks = import_module("199-disk-union")

NATIVE = F(2367, 1000)
RIVAL = F(101, 20)
DILATION = F(1025, 1024)
STEP = F(1, 4)
MESH = F(1, 8)


def count_interval(interval):
    left, right = interval
    return disks.count_interval(
        DILATION * NATIVE, DILATION * RIVAL,
        DILATION * left, DILATION * right, MESH,
    )


def main(jobs):
    limit = NATIVE + RIVAL
    intervals = []
    left = F(0)
    while left < limit:
        right = min(left + STEP, limit)
        intervals.append((left, right))
        left = right
    assert intervals[0][0] == 0 and intervals[-1][1] == F(7417, 1000)
    assert all(u[1] == v[0] for u, v in zip(intervals, intervals[1:]))
    with ProcessPoolExecutor(jobs) as workers:
        counts = list(workers.map(count_interval, intervals))
    assert counts == [3] * 12 + [4] * 18
    assert DILATION**2 > 1 + F(1, 1024)
    print(f"{len(counts)} intervals cover 0 <= separation <= {limit}.")
    print(f"At most four modes through one after dilation by {DILATION}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    options = parser.parse_args()
    if options.jobs < 1:
        parser.error("--jobs must be positive")
    main(options.jobs)
