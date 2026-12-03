"""Check the 296 wall at a larger native radius, using separately certified exterior bounds."""

import argparse
import csv
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import partial
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
wall = import_module("296-fitted-walls")
tails = import_module("301-forward-tail")
energy = import_module("303-multiplier-limit")
RADIUS = F(4601, 2000)


def verify(piece, method, radius=RADIUS):
    checked_method = "center" if method == "tail" else method
    with (
        patch.object(wall.curve, "RADIUS", radius),
        patch.object(tails.front, "prepare", partial(tails.prepare, radius=radius)),
    ):
        return wall.verify(piece, checked_method)


def manifest():
    original = {p: (m, values[:3]) for p, m, values in wall.manifest()}
    records = {}
    with (directory / "304-fixed-wall.tsv").open() as source:
        for row in csv.DictReader(source, delimiter="\t"):
            piece = tuple(int(row[name]) for name in ("panel", "part", "parts"))
            bounds = tuple(F(row[name]) for name in ("x_lower", "x_upper", "max_offset"))
            counts = tuple(int(row[name]) for name in ("spatial", "curvature", "projective"))
            method = row["method"]
            assert original[piece] == (method, bounds)
            assert piece not in records and min(counts) > 0
            records[piece] = (method, (*bounds, *counts))
    assert records.keys() == original.keys()
    assert len(records) == 205 and len({p[0] for p in records}) == 108
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--radius", type=F, default=RADIUS)
    parser.add_argument("--panels", nargs="+", type=int, default=range(108))
    parser.add_argument("--audit", action="store_true")
    options = parser.parse_args()
    assert F(23, 10) <= options.radius <= RADIUS
    assert not energy.failing_rows(options.radius, energy.energy_rows())
    with patch.object(wall.curve, "RADIUS", options.radius):
        wall.curve.facets()
    saved = manifest()
    if options.audit:
        totals = [sum(v[k] for _, v in saved.values()) for k in (3, 4, 5)]
        print(f"All {len(saved)} pieces cover the 108 panels at {RADIUS}: {totals}.")
        sys.exit(0)
    tasks = sorted(saved, key=lambda p: -saved[p][1][-1])
    with ProcessPoolExecutor(options.jobs) as pool:
        work = {
            pool.submit(verify, p, saved[p][0], options.radius): (p, saved[p][0])
            for p in tasks if p[0] in options.panels
        }
        failures = 0
        for future in as_completed(work):
            piece, method = work[future]
            try:
                result = future.result()
                if options.radius == RADIUS:
                    assert result[:3] == piece and result[3:] == saved[piece][1]
                print(*result, method, sep="\t", flush=True)
            except RuntimeError as exc:
                failures += 1
                print("Unresolved", *piece, method, exc, sep="\t", flush=True)
    if failures:
        sys.exit(f"{failures} unresolved pieces")
