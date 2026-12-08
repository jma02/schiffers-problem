"""Audit saved wall exclusions, or independently recompute the recorded boxes."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
trial = import_module("325-list-two")
allowed_scales = (F(1), F(513, 512), F(4105, 4096))


def records():
    rows = []
    for line in (directory / "327-enclosure.tsv").read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        a, scale, panel, strip, parts, prior, depth, boxes = line.split()
        row = F(a), F(scale), *map(int, (panel, strip, parts, prior, depth, boxes))
        a, scale, panel, strip, parts, prior, depth, boxes = row
        assert a in (F(947,400), F(296,125)) and scale in allowed_scales
        assert panel in range(99) and parts in (1, 2, 4, 8) and strip in range(parts)
        assert prior in (0, 1) and 1 <= depth <= 18 and boxes >= 0
        rows.append(row)
    assert len(rows) == len(set(row[:-1] for row in rows))
    return rows


def audit(rows, target, scale):
    # Every saved dyadic interval occupies whole eighths of its parent panel.
    covered = [set() for _ in range(99)]
    for a, cap, panel, strip, parts, _, _, _ in rows:
        if a >= target and cap <= scale:
            covered[panel].update(range(8*strip//parts, 8*(strip+1)//parts))
    pending = [i for i, eighths in enumerate(covered) if len(eighths) != 8]
    print(f"Native {target}, final scale {scale}: {99-len(pending)}/99; pending {pending}.")


def replay(row):
    a, scale, panel, strip, parts, prior, depth, boxes = row
    wall = trial.wall
    wall.RADIUS = wall.previous.RADIUS = a
    task = wall.panels()[panel]
    if parts > 1:
        level, face, lo, hi = task
        step = (F(hi)-F(lo))/parts
        left, right = F(lo)+strip*step, F(lo)+(strip+1)*step
        assert F(float(left)) == left and F(float(right)) == right
        task = level, face, float(left), float(right)
    result = wall.check_piece(task, final_scale=scale, prior_enclosure=bool(prior), max_depth=depth)
    assert result == boxes, (row, result)
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--recorded", action="store_true", help="recompute the interval certificates")
    parser.add_argument("--panel", type=int, choices=range(99))
    parser.add_argument("--jobs", type=int, default=1)
    options = parser.parse_args()
    rows = records()
    for target in (F(947,400), F(296,125)):
        for scale in allowed_scales[1:]:
            audit(rows, target, scale)
    if options.recorded:
        selected = [row for row in rows if options.panel in (None, row[2])]
        if not selected or options.jobs < 1:
            parser.error("a recorded panel and a positive worker count are required")
        with ProcessPoolExecutor(options.jobs) as pool:
            print(f"Replayed {len(selected)} certificates on {sum(pool.map(replay, selected))} boxes.")
