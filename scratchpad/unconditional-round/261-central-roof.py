"""Check the unshifted left and central walls in the 2.25 preliminary polygon."""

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
GROUPS = json.loads(Path(__file__).with_name("261-central-rows.json").read_text())
PANELS = (*range(17), *range(31, 60))


def run(panel):
    assert panel in PANELS
    bank = GROUPS[str(max(k for k in map(int, GROUPS) if k <= panel))]
    with patch.multiple(rear, A=F(9, 4), OFFSET=F(0), ROWS=bank):
        rear.energy_rows.cache_clear()
        return rear.run(panel, widen=F(69, 64))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--panels", type=int, nargs="+", default=PANELS)
    args = p.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool:
        for future in as_completed([pool.submit(run, i) for i in args.panels]):
            print(*future.result(), sep="\t", flush=True)
