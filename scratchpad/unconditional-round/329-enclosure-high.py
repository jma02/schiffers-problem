"""Replay the changed-cone and spectral exclusions at true radius 2.368."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
mixed = import_module("329-enclosure")
A, L = F(257, 256), mixed.RELAXED
SCALES = (F(1027, 1024), L, L, F(129, 128), L, A, 1)
GUARD_SCALES = (A, *SCALES[1:])
PAIRS = [(0, 1), (3, 1), (3, 2), (5, 4), (5, 6)]
GUARD_COUNTS = {(0, 1): (1546, 8), (3, 1): (243, 5), (3, 2): (2376, 8),
                (5, 4): (23, 3), (5, 6): (442, 6), (3, 3): (323, 7)}


def configure(scales):
    mixed.SCALES = scales
    mixed.MIXED = tuple((u, v, h*s) for (u, v, h), s in zip(mixed.BASE, scales))


def verify_geometry():
    configure(SCALES)
    assert mixed.transitions() == PAIRS
    assert all(c*c > mixed.HIGH**2*(u*u+v*v) for u, v, c in mixed.MIXED)
    original = mixed.unrecorded_eighths(mixed.HIGH)
    permitted = {38: {0, 1}, 40: {0, 1, 2, 3}, 85: {2, 3, 4, 5}, 97: {4, 5}}
    assert all(panel in permitted and missing <= permitted[panel] for panel, missing in original.items())
    # The alternate guards enlarge only the height of face 0. For j != 0
    # this weakens its cone comparison against 0 and leaves its height fixed.
    actual = {ij: mixed.vertices(mixed.physical_region(*ij)) for ij in GUARD_COUNTS}
    configure(GUARD_SCALES)
    for ij, points in actual.items():
        assert ij[1] != 0 and points
        region = mixed.physical_region(*ij)
        assert all(u*x+v*y <= h for x, y in points for u, v, h in region)
    return {panel: gap for panel, gap in original.items() if panel in (38, 40)}


def spectrum():
    configure(SCALES)
    count = mixed.wall.spectrum.count(mixed.MIXED, F(1, 26), F(1))
    assert count == ([3, 2], 38282)
    print("Five-mode spectral enclosure: [3,2] on 38,282 upper cells.", flush=True)


def cone_check(pair):
    configure(GUARD_SCALES)
    result = mixed.support((mixed.HIGH, *pair))
    assert result == GUARD_COUNTS[pair], (pair, result)
    print(f"PASS changed-cone/contact {pair}: {result[0]} boxes, depth {result[1]}.", flush=True)


def quarter(panel, index, scale):
    level, face, left, right = mixed.wall.panels()[panel]
    step = (F(right)-F(left))/4
    lo, hi = F(left)+index*step, F(left)+(index+1)*step
    mixed.wall.RADIUS = mixed.wall.previous.RADIUS = mixed.HIGH
    task = (level, face, mixed.checked_float(lo), mixed.checked_float(hi))
    return mixed.wall.check_piece(task, final_scale=scale, prior_enclosure=True, max_depth=18)


def rear_wall():
    assert quarter(97, 2, A) == 1593


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--finish", action="store_true", help="also test every still-unfilled forward quarter")
    options = parser.parse_args()
    if options.jobs < 1:
        parser.error("--jobs must be positive")
    gaps = verify_geometry()
    mixed.wall.previous.base.proof.w.wall.verify_constants()
    with ProcessPoolExecutor(options.jobs) as pool:
        tasks = [pool.submit(spectrum), pool.submit(rear_wall)]
        tasks += [pool.submit(cone_check, pair) for pair in GUARD_COUNTS]
        if options.finish:
            tasks += [pool.submit(quarter, panel, index, SCALES[0])
                      for panel, eighths in gaps.items() for index in sorted({e//2 for e in eighths})]
        for task in as_completed(tasks):
            task.result()
    if gaps and not options.finish:
        print("Unfilled forward intervals (panel: zero-based eighths):", gaps, flush=True)
    else:
        print("All wall contacts excluded; at most two one-wave candidates at true radius 2.368.", flush=True)
