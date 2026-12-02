"""Exclude unsigned forward contacts on the new 2.28 forward curve."""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
curve = import_module("279-forward-curve")
s = curve.wall
ROWS = json.loads(Path(__file__).with_name("279-forward-rows.json").read_text())


def verify(job):
    i, j, n = job
    assert 52 <= i <= 105 and 0 <= j < n
    rows = [[value / 4 for value in row] for row in ROWS[str(i)]]
    with (
        patch.multiple(
            s, RADIUS=curve.RADIUS, graph=curve.graph, shifted_cuts=curve.cuts
        ),
        patch.dict(s.BANK, {str(i): rows}),
    ):
        return s.verify((i, j, n))


def jobs():
    counts = {103: 2, 104: 4, 105: 2}
    return [
        (i, j, counts.get(i, 1))
        for i in range(52, 106)
        for j in range(counts.get(i, 1))
    ]


def audit():
    """Check the reported horizontal partition and every offset bound over W."""
    curve.geometry()
    cuts = curve.cuts()
    caps = s.guard.ORIGINAL_ROWS()
    batches = []
    spans = []
    total = [0, 0, 0]
    with Path(__file__).with_name("279-forward-replay.tsv").open() as handle:
        for record in csv.DictReader(handle, delimiter="\t"):
            i, j, n = (int(record[k]) for k in ("panel", "part", "parts"))
            l, r = cuts[i : i + 2]
            a, b = (l + (r - l) * t / n for t in (j, j + 1))
            assert (a, b) == (F(record["left"]), F(record["right"])) and a < b
            lower = min(curve.graph(x)[0] for x in (a, b))
            highest = min(
                max((s.WIDE * c - u * x) / v for x in (a, b))
                for u, v, c in caps
                if v > 0
            )
            assert F(record["max_offset"]) == F(
                ((highest - lower) * 1024).__ceil__(), 1024
            )
            batches.append((i, j, n))
            spans.append((a, b))
            for k, key in enumerate(
                ("spatial_leaves", "curvature_leaves", "projective_nodes")
            ):
                value = int(record[key])
                assert value > 0
                total[k] += value
    assert sorted(batches) == sorted(jobs())
    assert spans[0][0] == F(1, 2) and spans[-1][1] == curve.RIGHT
    assert all(b == c for (_, b), (c, _) in zip(spans, spans[1:]))
    print(
        f"{len(batches)} pieces cover 54 panels. Spatial, curvature and projective counts {total}."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--panels", nargs="+", type=int)
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    if args.audit:
        audit()
        sys.exit(0)
    curve.geometry()
    selected = [t for t in jobs() if args.panels is None or t[0] in args.panels]
    assert selected
    failures = []
    with ProcessPoolExecutor(args.jobs) as pool:
        fs = {pool.submit(verify, t): t for t in selected}
        for f in as_completed(fs):
            try:
                print(*f.result(), sep="\t", flush=True)
            except RuntimeError as exc:
                failures.append(fs[f])
                print("Unresolved", *fs[f], str(exc), sep="\t", flush=True)
    if failures:
        sys.exit(1)
