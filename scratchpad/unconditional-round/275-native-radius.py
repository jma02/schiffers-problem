"""Check the complete fixed enclosure for the planar one-wave theorem at 2.27."""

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
curve = import_module("271-inward-curve")
forward = import_module("271-forward-roof")
rear = import_module("272-rear-knot")
center = import_module("274-left-center")
wall = curve.shifted
RADIUS = F(227, 100)


def geometry():
    minimum, tangent_distance_squared, panels = curve.geometry()
    assert minimum == -F(289, 11264) and tangent_distance_squared > RADIUS**2
    cuts = curve.cuts()
    assert cuts == wall.shifted_cuts() and len(cuts) == 103 and panels == 102
    assert (cuts[0], cuts[-1]) == (-F(37635, 8192), F(47759, 8192))
    # The prefix verifiers read the old spline, which is identical here.
    for l, r in pairwise(cuts[:62]):
        assert curve.correction((l+r)/2) == (0, 0, 0)
        assert all(curve.correction(x)[:2] == (0, 0) for x in (l, r))
    # These are all tangent nodes of the 265 spectral polygon.
    nodes = set(cuts) | {F(j, 8) for j in range(-38, 50) if cuts[0] < F(j, 8) < cuts[-1]}
    assert min(-cuts[0], cuts[-1]) > RADIUS
    for x in nodes:
        y, slope, _ = wall.graph(x)
        cap = y - x * slope
        assert cap > 0 and cap**2 > RADIUS**2 * (1 + slope**2)
    return cuts


def jobs():
    return sorted(
        [p for p in center.jobs(center.PANELS) if p[0] < 18 or 22 < p[0] < 61]
        + list(rear.pieces())
        + list(forward.jobs())
    )


def run(piece):
    i = piece[0]
    if i >= 61:
        return forward.verify(piece)
    if 18 <= i <= 22:
        return rear.verify(piece)
    return center.verify(piece)


def audit():
    cuts = geometry()
    seen = []
    totals = [0, 0, 0]
    endpoints = []
    with (directory / "275-native-replay.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            i, j, n = [int(row[s]) for s in ("panel", "part", "parts")]
            l, r = cuts[i:i+2]
            xl, xr = F(row["x_lower"]), F(row["x_upper"])
            assert (xl, xr) == (l+(r-l)*j/n, l+(r-l)*(j+1)/n) and xl < xr
            # Reconstruct the maximum offset over W on this actual subpanel.
            lower = min(curve.graph(x)[0] for x in (xl, xr))
            bound = min(max((wall.WIDE*c-u*x)/v for x in (xl,xr))
                        for u,v,c in wall.guard.ORIGINAL_ROWS() if v > 0) - lower
            assert F(row["max_offset"]) == F((1024*bound).__ceil__(), 1024)
            endpoints.append((xl, xr))
            seen.append((i, j, n))
            for k, label in enumerate(("spatial_cells", "curvature_cells", "projective_nodes")):
                work = int(row[label])
                assert work > 0
                totals[k] += work
    assert seen == jobs() and {i for i, _, _ in seen} == set(range(102))
    assert endpoints[0][0] == cuts[0] and endpoints[-1][1] == cuts[-1]
    assert all(a[1] == b[0] for a, b in pairwise(endpoints))
    print(f"{len(seen)} pieces cover 102 panels. Replay totals: {totals}.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--audit", action="store_true")
    p.add_argument("--geometry", action="store_true")
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--panels", type=int, nargs="+")
    args = p.parse_args()
    if args.audit:
        audit()
    elif args.geometry:
        geometry()
        print("The corrected curve fits the spectral polygon. Its tangents clear the native disk.")
    else:
        geometry()
        tasks = [t for t in jobs() if args.panels is None or t[0] in args.panels]
        assert tasks
        with ProcessPoolExecutor(args.jobs) as pool:
            for future in as_completed([pool.submit(run, t) for t in tasks]):
                print(*future.result(), sep="\t", flush=True)
