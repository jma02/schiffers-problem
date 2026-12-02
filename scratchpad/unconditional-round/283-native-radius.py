"""Replay the 2.2825 lifted wall comparison and its spectral enclosure."""

import argparse
import csv
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
lifted = import_module("283-lifted-walls")
joined = import_module("281-joined-spectrum")
RADIUS = F(913, 400)
LIFT = F(1, 128)
RIGHT = joined.axial.axial.SIDE_CAP[1] + joined.axial.RIGHT[joined.axial.HIGH]


def geometry():
    lifted.rear.curve.geometry()
    lifted.front.curve.geometry()
    cuts = lifted.front.curve.cuts()
    assert cuts[:53] == lifted.rear.curve.base.cuts()[:53]
    assert joined.LEFT == cuts[0] == -F(37635, 8192)
    assert joined.JOIN == cuts[52] == F(1, 2)
    assert cuts[105] == RIGHT == F(49295, 8192)
    assert RADIUS < joined.axial.HIGH < F(23, 10)
    assert joined.rear.graph(joined.JOIN)[:2] == joined.front.graph(joined.JOIN)[:2]
    facets = joined.rows(LIFT, RIGHT)
    assert all(c > 0 and c**2 > RADIUS**2 * (u**2 + v**2) for u, v, c in facets)
    return cuts, facets


def jobs():
    return sorted([
        *lifted.rear.pieces(range(52)),
        *(job for job in lifted.front.jobs() if job[0] <= 104),
    ])


def run(job):
    return lifted.verify(job, radius=RADIUS, height=LIFT)


def audit():
    cuts, _ = geometry()
    wall = joined.wall
    coarse = wall.guard.ORIGINAL_ROWS()
    with (directory / "283-native-replay.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    seen, spans = [], []
    totals = [0, 0, 0]
    smallest = None
    for row in rows:
        i, j, n = (int(row[k]) for k in ("panel", "part", "parts"))
        l, r = cuts[i : i + 2]
        xl, xr = (l + (r - l) * k / n for k in (j, j + 1))
        assert (F(row["x_lower"]), F(row["x_upper"])) == (xl, xr) and xl < xr
        data = [joined.graph(t) for t in (xl, xr)]
        floor = min(y for y, s, c in data) + LIFT
        top = min(max((wall.WIDE * c - u * t) / v for t in (xl, xr)) for u, v, c in coarse if v > 0)
        assert F(row["max_offset"]) == F(((top - floor) * 1024).__ceil__(), 1024)
        slopes = [s for y, s, c in data]
        intercept = floor - max(s * t for s in slopes for t in (xl, xr))
        distance_sq = intercept**2 / (1 + max(s**2 for s in slopes))
        assert intercept > 0 and distance_sq > RADIUS**2
        smallest = distance_sq if smallest is None else min(smallest, distance_sq)
        seen.append((i, j, n))
        spans.append((xl, xr))
        for k, label in enumerate(("spatial_cells", "curvature_cells", "projective_nodes")):
            work = int(row[label])
            assert work > 0
            totals[k] += work
    assert seen == jobs() and {i for i, j, n in seen} == set(range(105))
    assert all(u[1] == v[0] for u, v in pairwise(spans))
    assert spans[0][0] == joined.LEFT and spans[-1][1] == RIGHT
    print(f"{len(seen)} closed pieces cover 105 panels. Replay totals {totals}.")
    print(f"Minimum squared tangent separation bound {smallest}.")


def spectrum():
    _, facets = geometry()
    counts, cells = joined.wall.guard.roof.poly.spectrum.count(facets, F(1, 32))
    print(f"Uniform lift {LIFT}, {cells} upper cells, parity bounds {counts}.", flush=True)
    assert (counts, cells) == ([2, 0], 30362)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--audit", action="store_true")
    mode.add_argument("--spectrum", action="store_true")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--panels", type=int, nargs="+")
    args = parser.parse_args()
    if args.audit:
        audit()
    elif args.spectrum:
        spectrum()
    else:
        geometry()
        tasks = [j for j in jobs() if args.panels is None or j[0] in args.panels]
        assert tasks
        with ProcessPoolExecutor(args.jobs) as pool:
            for future in as_completed([pool.submit(run, job) for job in tasks]):
                print(*future.result(), sep="\t", flush=True)
