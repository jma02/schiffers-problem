"""Projective common-monopole comparison on the original polygon's central panels."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
rear = import_module("254-rear-projective")
TABLE = json.loads(Path(__file__).with_name("257-central-rows.json").read_text())


def run(panel):
    assert 31 <= panel < 60
    key = max(k for k in map(int, TABLE) if k <= panel)
    with patch.object(rear, "ROWS", TABLE[str(key)]):
        rear.energy_rows.cache_clear()
        return rear.run(panel, widen=F(1))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--panels", nargs="+", type=int, default=list(range(31, 60)))
    args = parser.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool:
        tasks = {pool.submit(run, p): p for p in args.panels}
        for future in as_completed(tasks):
            panel = tasks[future]
            try:
                result = future.result()
            except Exception as exc:
                print("Unresolved", panel, repr(exc), sep="\t", flush=True)
                raise
            print(*result, sep="\t", flush=True)
