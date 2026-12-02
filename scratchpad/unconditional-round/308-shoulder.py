"""Exclude contact down to zero offset on panels 46--48 at kR=2.305."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from pathlib import Path

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
previous = import_module("303-shoulder")
RADIUS = F(461, 200)


@cache
def fitted_rows():
    rows = json.loads((directory / "308-shoulder-rows.json").read_text())
    assert set(rows) == {"46", "47", "48"} and previous.RADIUS == RADIUS
    weights = [(int(i), lam, eta) for i, bank in rows.items() for lam, eta, _ in bank]
    assert not previous.energy.failing_rows(RADIUS, weights)
    return rows


def verify(piece):
    return previous.verify(piece, "directional", F(0), rows=fitted_rows())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--jobs", type=int, default=4)
    options = parser.parse_args()
    fitted_rows()
    saved = previous.manifest(directory / "308-shoulder.tsv", F(0))
    if options.audit:
        totals = [sum(v[i] for v in saved.values()) for i in (3, 4, 5)]
        print(f"All {len(saved)} quarters start at zero offset. Accepted counts {totals}.")
    else:
        with ProcessPoolExecutor(options.jobs) as pool:
            for row in pool.map(verify, saved):
                assert row[3:] == saved[row[:3]]
                print(*row, sep="\t", flush=True)
