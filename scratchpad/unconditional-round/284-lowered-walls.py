"""Certify contacts on eleven central forward panels at a reduced uniform lift."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
lifted = import_module("283-lifted-walls")
EXTRA = json.loads(Path(__file__).with_name("284-lowered-rows.json").read_text())
HEIGHT = F(7, 512)


def verify(job):
    panel, part, parts = job
    assert 63 <= panel <= 73 and 0 <= part < parts
    key = str(panel)
    rows = lifted.front.ROWS[key] + EXTRA[key]
    with patch.dict(lifted.front.ROWS, {key: rows}):
        return lifted.verify(job, F(457, 200), HEIGHT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    lifted.front.curve.geometry()
    jobs = [(i, j, 4) for i in range(63, 74) for j in range(4)]
    with ProcessPoolExecutor(args.jobs) as pool:
        for f in as_completed([pool.submit(verify, j) for j in jobs]):
            print(*f.result(), sep="\t", flush=True)
