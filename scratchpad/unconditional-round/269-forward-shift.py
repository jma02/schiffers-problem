"""Repair selected unsigned forward panels of the shifted graph at native radius 2.26."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
shifted = import_module("265-shifted-roof")
ROWS = json.loads(Path(__file__).with_name("269-shifted-rows.json").read_text())


def run(panel):
    bank = [[v / 4 for v in row] for row in ROWS[str(panel)]]
    with patch.dict(shifted.BANK, {str(panel): bank}):
        return shifted.verify((panel, 0, 1))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--panels", nargs="+", type=int, default=sorted(map(int, ROWS)))
    args = parser.parse_args()
    errors = []
    with ProcessPoolExecutor(args.jobs) as pool:
        pending = {pool.submit(run, i): i for i in args.panels}
        for f in as_completed(pending):
            try:
                print(*f.result(), sep="\t", flush=True)
            except RuntimeError as exc:
                errors.append(pending[f])
                print("Unresolved", pending[f], str(exc), sep="\t", flush=True)
    if errors:
        sys.exit(1)
