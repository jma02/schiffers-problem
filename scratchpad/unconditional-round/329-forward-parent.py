"""Replay all 16 tiles of the forward axial support rectangle at kR = 2.301."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
forward = import_module("328-weighted-forward")
parent_key = (1, 0, 3)
parent = (F(50063, 8192), F(3224715, 524288), F(0), F(1, 8))

# Counts returned by the axial replay, then weighted spatial boxes and residual charts.
records = [
    (44, 0, 1866, 270198, 7, 16, 176), (44, 0, 1863, 268645, 7, 16, 164),
    (4, 0, 154, 31196, 2, 0, 0), (4, 0, 155, 31379, 2, 0, 0),
    (40, 0, 1694, 230954, 7, 16, 125), (32, 0, 1382, 170797, 7, 16, 94),
    (4, 0, 156, 31374, 2, 0, 0), (4, 0, 156, 31302, 2, 0, 0),
    (32, 0, 1370, 182969, 7, 14, 59), (28, 0, 1189, 206646, 7, 8, 28),
    (4, 0, 156, 31288, 2, 0, 0), (4, 0, 155, 30236, 2, 0, 0),
    (28, 0, 1146, 207875, 7, 6, 7), (22, 0, 891, 208435, 7, 0, 0),
    (4, 0, 154, 28874, 2, 0, 0), (4, 0, 154, 28546, 2, 0, 0),
]


def replay(index):
    box = parent
    for digit in f"{index:04b}":
        box = forward.p.split(box)[int(digit)]

    ordinary = forward.native.base.previous.check_cell
    weighted = charts = 0

    def check(current):
        nonlocal weighted, charts
        result = ordinary(current)
        if result[0] or max(current[1]-current[0], current[3]-current[2]) > F(1, 512):
            return result
        leaves, missing = forward.old_coverage(current)
        if len(missing) > 16 or any(row[2] for row in missing):
            return result
        for low, high, _, *chart in missing:
            defect = forward.verify_weighted(current, (low, high), chart, 4)
            if not defect > forward.const(F(1, 1000)).hi:
                return result
        weighted += 1
        charts += len(missing)
        return True, leaves, 1

    with patch.object(forward.native.base.previous, "check_cell", check):
        result = forward.native.verify(forward.a, (*parent_key, box))
    observed = (*result[-5:], weighted, charts)
    assert observed == records[index], (index, observed, records[index])
    return observed


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--tile", type=int, choices=range(16))
    options = parser.parse_args()
    if options.jobs < 1:
        parser.error("--jobs must be positive")
    forward.moment.w.wall.verify_constants()
    assert [t[3] for t in forward.native.regions() if t[:3] == parent_key] == [parent]
    indices = range(16) if options.tile is None else [options.tile]
    with ProcessPoolExecutor(min(options.jobs, len(indices))) as pool:
        futures = {pool.submit(replay, i): i for i in indices}
        for job in as_completed(futures):
            print(f"Tile {futures[job]:04b}: {job.result()}", flush=True)
    print(f"Verified {len(indices)} of 16 forward tiles.", flush=True)
