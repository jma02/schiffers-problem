"""Verify the 2.295 fitted comparison on all forward panels using local row banks."""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
fitted = import_module("291-fitted-curve")
reference = import_module("287-fitted-walls")
ROWS = json.loads((directory / "292-fitted-rows.json").read_text())


def verify(piece):
    i, j, n = piece
    assert 52 <= i <= 105 and 0 <= j < n
    with (
        patch.object(reference, "curve", fitted),
        patch.dict(reference.ROWS, {str(i): ROWS[str(i)]}),
    ):
        return reference.verify(piece, "fitted")


def audit():
    fitted.facets()
    cuts = fitted.cuts()
    records = []
    ends = []
    expected = {}
    counts = [0, 0, 0]
    caps = fitted.wall.guard.ORIGINAL_ROWS()
    with (directory / "292-fitted-replay.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            i, j, n = (int(row[k]) for k in ("panel", "part", "parts"))
            assert 52 <= i <= 105 and 0 <= j < n
            left, right = cuts[i : i + 2]
            xl, xr = (left + (right - left) * k / n for k in (j, j + 1))
            assert (xl, xr) == (F(row["left"]), F(row["right"])) and xl < xr
            lo = min(fitted.graph(x)[0] for x in (xl, xr))
            cap = min(
                max((fitted.wall.WIDE * c - a * x) / b for x in (xl, xr))
                for a, b, c in caps
                if b > 0
            )
            offset = F(((cap - lo) * 1024).__ceil__(), 1024)
            assert F(row["max_offset"]) == offset
            work = tuple(int(row[k]) for k in ("spatial", "curvature", "projective"))
            assert all(v > 0 for v in work)
            counts = [a + b for a, b in zip(counts, work, strict=True)]
            job = (i, j, n)
            records.append(job)
            ends.append((xl, xr))
            expected[job] = (xl, xr, offset, *work)
    assert len(set(records)) == len(records) and {i for i, _, _ in records} == set(
        range(52, 106)
    )
    assert ends[0][0] == F(1, 2) and ends[-1][1] == F(49679, 8192)
    assert all(r == l for (_, r), (l, _) in pairwise(ends))
    return records, expected, counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--panels", type=int, nargs="+")
    args = parser.parse_args()
    tasks, expected, counts = audit()
    if args.audit:
        print(
            f"{len(tasks)} pieces cover 54 panels. Spatial, curvature and projective counts {counts}."
        )
    else:
        if args.panels is not None:
            tasks = [t for t in tasks if t[0] in args.panels]
        assert tasks
        with ProcessPoolExecutor(args.jobs) as pool:
            for future in as_completed([pool.submit(verify, t) for t in tasks]):
                row = future.result()
                assert row[3:] == expected[row[:3]]
                print(*row, sep="\t", flush=True)
