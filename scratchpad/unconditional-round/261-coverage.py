"""Check all replay intervals and the final rational containment at kR=9/4."""

import csv
import sys
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
physical = import_module("245-translated-enclosure")
RADIUS = F(9, 4)


def read_panels():
    covered = {}
    for name, start, end in (
        ("261-central-replay.tsv", "x_lower", "x_upper"),
        ("258-rear-replay.tsv", "x_lower", "x_upper"),
        ("260-forward-replay.tsv", "left", "right"),
    ):
        with (directory / name).open() as file:
            for row in csv.DictReader(file, delimiter="\t"):
                if "polygon_scale" in row and F(row["polygon_scale"]) != F(69, 64):
                    continue
                panel = int(row["panel"])
                assert panel not in covered and (row["part"], row["parts"]) == ("0", "1")
                covered[panel] = F(row[start]), F(row[end])
    return covered


def check():
    physical.configure()
    cuts = physical.graph_region()
    covered = read_panels()
    assert len(cuts) == 102 and set(covered) == set(range(101))
    assert all(covered[i] == limits for i, limits in enumerate(pairwise(cuts)))
    assert (cuts[0], cuts[-1]) == (F(-37635, 8192), F(46735, 8192))

    # Reconstruct the rows passed to the [2, 0] spectral calculation in 237.
    wall = physical.previous
    rows = physical.ORIGINAL_ROWS()
    for j in range(-20, 25):
        x = F(j, 4)
        height, slope, _ = wall.curve(x, wall.RIGHT)
        rows.append((-slope, F(1), height - slope * x))

    for a, b, c in rows:
        assert b >= 0 and c > 0 and c**2 > RADIUS**2 * (a**2 + b**2)
        for left, right in pairwise(cuts):
            mid = (left + right) / 2
            height, slope, second = wall.curve(mid, wall.TIP)
            points = [left, right]
            if b * second:
                critical = mid - (a + b * slope) / (b * second)
                if left < critical < right:
                    points.append(critical)
            for t in points:
                y = height + slope * (t - mid) + second * (t - mid) ** 2 / 2
                assert a * t + b * y <= c
    print("All 101 panel intervals match. The native disk and both reflected curves fit the spectral polygon.")


if __name__ == "__main__":
    check()
