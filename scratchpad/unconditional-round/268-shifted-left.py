"""Close the remaining left-hand panels of the translated 2.26 roof."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
shifted = import_module("265-shifted-roof")
previous = import_module("258-unshifted-rear")
original_check = shifted.forward.adaptive_cell
EXTRA = json.loads(Path(__file__).with_name("268-extra-rows.json").read_text())
REMAINING = (0, 1, 2, 19, 21)


def check(cell, ratios):
    left, right, bottom, _ = cell
    yl, yr = (shifted.graph(x)[0] for x in (left, right))
    for u, v, c in shifted.guard.ORIGINAL_ROWS():
        if (
            v > 0
            and min(u * left + v * yl, u * right + v * yr) + v * bottom
            > shifted.WIDE * c
        ):
            return 0, 0
    return original_check(cell, ratios=(0.15, 0.4, 0.025, 0.002, 2**-13))


def verify(piece):
    index = piece[0]
    rows = [
        *shifted.BANK[str(index)],
        *previous.ROWS,
        *shifted.rear.ROWS,
        *EXTRA.get(str(index), ()),
    ]
    bank = list(dict.fromkeys(tuple(z) for z in rows))
    with (
        patch.dict(shifted.BANK, {str(index): bank}),
        patch.object(shifted.forward, "adaptive_cell", check),
    ):
        return shifted.verify(piece)


def left_panel(i):
    assert 0 <= i <= 32
    task = (i, 0, 1)
    return verify(task) if i in REMAINING else shifted.verify(task)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    group = p.add_mutually_exclusive_group()
    group.add_argument("--all-left", action="store_true")
    group.add_argument("--panels", nargs="+", type=int)
    p.add_argument("--jobs", type=int, default=3)
    args = p.parse_args()
    panels = range(33) if args.all_left else (args.panels or REMAINING)
    with ProcessPoolExecutor(args.jobs) as pool:
        for result in pool.map(left_panel, panels):
            print(*result, sep="\t", flush=True)
