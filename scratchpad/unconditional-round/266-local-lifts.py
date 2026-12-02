"""Check constant vertical contact offsets for the original forward spline at radius 2.27."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import partial
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
base = import_module("260-forward-zero")
rear = base.rear
DATA = json.loads(Path(__file__).with_name("266-lift-rows.json").read_text())
native = F(227, 100)


def verify(i):
    offset, encoded = DATA[str(i)]
    rows = [[v / 4 for v in item] for item in encoded]
    original = rear.guard.graph_region

    def region():
        cuts = original()
        right = cuts[-1]
        cuts = [*cuts, *(right + F(j, 32) for j in range(1, 5))]
        rear.guard.engine.CUTS = cuts
        return cuts

    tests = partial(base.adaptive_cell, ratios=(2**-13, 2**-9, 2**-6, 0.125))
    with (
        patch.object(rear.guard, "graph_region", region),
        patch.multiple(rear, A=native, OFFSET=F(offset), ROWS=rows, check_cell=tests),
    ):
        rear.energy_rows.cache_clear()
        rear.pair.corners.cache_clear()
        rear.pair.location.cache_clear()
        return (*rear.run(i, widen=base.WIDE), offset)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels", nargs="+", type=int, default=sorted(map(int, DATA)))
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    with ProcessPoolExecutor(args.jobs) as pool:
        for res in pool.map(verify, args.panels):
            print(*res, sep="\t", flush=True)
