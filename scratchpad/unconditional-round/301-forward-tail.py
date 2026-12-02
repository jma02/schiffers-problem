"""Verify panel 31 at radius 2.30 with separate directional tail bounds."""

import argparse
import csv
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
curve = import_module("296-fitted-curve")
front = curve.wall.rear.front
pair = front.paired
ordinary_prepare = front.prepare
PANEL = 31
PARTS = 8
REPLAY = directory / "301-forward-tail.tsv"


def prepare(cell, *, radius=F(23, 10)):
    data = ordinary_prepare(cell)
    xl, xr, bottom, top = cell
    y, slope, _ = curve.graph((xl + xr) / 2)
    yl, sl, _ = curve.graph(xl)
    yr, sr, _ = curve.graph(xr)
    xx = pair.interval(xl, xr)
    yy = pair.interval(min(yl, yr) + bottom, y + abs(slope) * (xr - xl) / 2 + top)
    radial_lower = (xx.sqr() + yy.sqr()).sqrt().lo
    anchor = F(int(float(radial_lower) * 64), 64)
    assert 2 < anchor < 24 and radius < anchor and float(anchor) <= radial_lower
    assert pair.A == curve.RADIUS == radius and pair.w.wall.ORDER == 24
    tails = pair.w.jets.tail_table(pair.A, anchor).copy()
    length = pair.const(1 + max(sl * sl, sr * sr)).sqrt()
    first = length * tails[2, 2].sqrt()
    tails["primitive_weights"] = (
        tails[2, 0].sqrt(),
        first,
        length.sqr() * tails[2, 4].sqrt(),
        first,
    )
    return (*data[:4], tails)


def verify(piece):
    assert piece[0] == PANEL
    release = import_module("296-fitted-walls")
    with patch.object(front, "prepare", prepare):
        return release.verify(piece, "center")


def audit_constants():
    """Check the rational ladder identity and the outward moment enclosures."""
    curve.facets()
    a = curve.RADIUS
    engine = pair.jet.w
    n0 = engine.wall.ORDER
    assert n0 == 24
    for n in (1, 2, 25, 26, 127):
        for r in (F(2), F(201, 64), F(7, 2), F(24)):
            first = (1 + (1 + 2 * n / r)) / 2
            second = (3 + (1 + 2 * n / r) * (1 + 2 * (n + 1) / r)) / 4
            gap = (2 * n - 1) * (r - 2) + 2 * (n - 1)
            assert first == 1 + n / r and 2 * r**2 * (first**2 - second) == gap >= 0

    # Newton's forward differences sum the geometric polynomial independently
    # of the powers and raw moment formulas used to build the interval table.
    trace = engine.trace
    for anchor in (F(201, 64), F(27, 8), F(7, 2), F(15, 4)):
        cr, ca = (trace.ratio_previous(n0, r) for r in (anchor, a))
        z = ((2 * n0 / anchor + cr) / (2 * n0 / a - ca)) ** 2
        assert 0 < z < 1
        mass = trace.tail_bounds(a, anchor, n0)[2, 0]
        table = engine.jets.tail_table(a, anchor)
        for p in (0, 2, 4):
            values = [(1 + (n0 + k) / anchor) ** p for k in range(p + 1)]
            exact_sum = -values[0]
            for j in range(p + 1):
                exact_sum += values[0] * z**j / (1 - z) ** (j + 1)
                values = [v - u for u, v in pairwise(values)]
            expected = mass * exact_sum * (1 - z) / z
            enclosure = table[2, p]
            assert 0 < expected <= F.from_float(float(enclosure.hi))
            assert expected <= F.from_float(float(enclosure.sqrt().hi)) ** 2


def manifest():
    cuts = curve.cuts()
    l, r = cuts[PANEL : PANEL + 2]
    assert (l, r) == (F(-11, 8), F(-5, 4))
    expected = {}
    with REPLAY.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            job = tuple(int(row[k]) for k in ("panel", "part", "parts"))
            i, j, n = job
            assert i == PANEL and n == PARTS and j == len(expected)
            x, z = (l + (r - l) * t / n for t in (j, j + 1))
            assert (x, z) == (F(row["left"]), F(row["right"]))
            ceiling = min(
                max((curve.wall.WIDE * h - u * t) / v for t in (x, z))
                for u, v, h in curve.wall.guard.ORIGINAL_ROWS()
                if v > 0
            )
            height = min(curve.graph(t)[0] for t in (x, z))
            top = F(((ceiling - height) * 1024).__ceil__(), 1024)
            assert top == F(row["max_offset"])
            work = tuple(int(row[k]) for k in ("spatial", "curvature", "projective"))
            assert min(work) > 0
            expected[job] = (x, z, top, *work)
    assert len(expected) == PARTS
    return expected


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--part", type=int, nargs="+")
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--constants", action="store_true")
    options = parser.parse_args()
    audit_constants()
    if options.constants:
        print("Rational ladder and outward moment checks passed.")
    else:
        expected = manifest()
        if options.audit:
            totals = [sum(r[k] for r in expected.values()) for k in (3, 4, 5)]
            print(f"{PARTS} pieces cover panel {PANEL}. Accepted counts {totals}.")
        else:
            jobs = [j for j in expected if options.part is None or j[1] in options.part]
            assert jobs
            with ProcessPoolExecutor(options.jobs) as pool:
                for future in as_completed([pool.submit(verify, job) for job in jobs]):
                    row = future.result()
                    assert expected[row[:3]] == row[3:]
                    print(*row, sep="\t", flush=True)
