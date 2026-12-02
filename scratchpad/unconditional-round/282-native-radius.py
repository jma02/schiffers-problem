"""Join the physical comparisons for a native disk of scaled radius 57/25."""

import argparse
import csv
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
spectral = import_module("281-joined-spectrum")
rear = import_module("280-rear-roof")
front = import_module("279-forward-roof")
RADIUS = F(57, 25)


def geometry():
    rear.curve.geometry()
    front.curve.geometry()
    cuts = front.curve.cuts()
    assert cuts[:53] == rear.curve.base.cuts()[:53]
    assert rear.RADIUS == front.curve.RADIUS == spectral.A == RADIUS
    assert (cuts[0], cuts[52]) == (spectral.LEFT, spectral.JOIN)
    assert cuts[103] < spectral.RIGHT < cuts[104]
    assert spectral.graph(spectral.JOIN)[:2] == rear.curve.graph(spectral.JOIN)[:2]
    spectral.rows()  # Reconstruct every tangent and verify disk containment.
    return cuts


def jobs():
    return sorted([*rear.pieces(range(52)), *(t for t in front.jobs() if t[0] < 103 or t[:2] == (103, 0))])


def run(job):
    return rear.verify(job) if job[0] < 52 else front.verify(job)


def audit():
    cuts = geometry()
    seen, segments = [], []
    totals = [0, 0, 0]
    with (here/"282-native-replay.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            i, j, n = (int(row[key]) for key in ("panel", "part", "parts"))
            l, r = cuts[i:i+2]
            x, z = (l+(r-l)*t/n for t in (j,j+1))
            assert (x,z) == (F(row["x_lower"]), F(row["x_upper"])) and x<z
            height = min(spectral.graph(t)[0] for t in (x,z))
            w = spectral.wall
            cap = min(max((w.WIDE*c-u*t)/v for t in (x,z)) for u,v,c in w.guard.ORIGINAL_ROWS() if v>0)
            assert F(row["max_offset"]) == F(((cap-height)*1024).__ceil__(),1024)
            seen.append((i,j,n))
            segments.append((x,z))
            for k,key in enumerate(("spatial_cells","curvature_cells","projective_nodes")):
                work = int(row[key])
                assert work > 0
                totals[k] += work
    assert seen == jobs() and {i for i,_,_ in seen} == set(range(104))
    assert all(a[1] == b[0] for a,b in pairwise(segments))
    assert segments[0][0] == spectral.LEFT and segments[-1][1] == spectral.RIGHT
    print(f"{len(seen)} closed pieces cover the axial slab in 104 panels. Replay totals {totals}.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--audit", action="store_true")
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--panels", type=int, nargs="+")
    args = p.parse_args()
    if args.audit:
        audit()
    else:
        geometry()
        checks = [t for t in jobs() if args.panels is None or t[0] in args.panels]
        assert checks
        with ProcessPoolExecutor(args.jobs) as pool:
            futures = {pool.submit(run,t):t for t in checks}
            bad = 0
            for f in as_completed(futures):
                try:
                    print(*f.result(), sep="\t", flush=True)
                except RuntimeError as exc:
                    print("Unresolved", *futures[f], exc, sep="\t", flush=True)
                    bad += 1
        if bad:
            sys.exit(f"{bad} unresolved pieces")
