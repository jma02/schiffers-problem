"""Exclude unsigned forward contacts on the inward 2.27 candidate."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
curve = import_module("271-inward-curve")
s = curve.shifted
ROWS = json.loads(Path(__file__).with_name("271-forward-rows.json").read_text())


def verify(job):
    i, j, n = job
    assert 61 <= i <= 101 and 0 <= j < n
    rows = [[value / 4 for value in row] for row in ROWS[str(i)]]
    with (
        patch.multiple(s, RADIUS=F(227, 100), graph=curve.graph),
        patch.dict(s.BANK, {str(i): rows}),
    ):
        return s.verify((i, j, n))


def jobs():
    return [
        (i, 0, 1) for i in [63, 99, *[k for k in range(61, 102) if k not in (63, 99)]]
    ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--panels", nargs="+", type=int)
    args = parser.parse_args()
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
