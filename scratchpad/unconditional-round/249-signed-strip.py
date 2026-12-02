"""Exclude upper supporting contacts in the full signed strip at radius 2.235."""

import argparse
import contextlib
import io
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import lru_cache
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
pilot = import_module("248-signed-pilot")
sign = pilot.sign
RADIUS = F(447, 200)
PHASES = json.loads(Path(__file__).with_name("242-odd-rows.json").read_text())
EXTRA = [
    (192, 80, 130),
    (192, 80, 138),
    (224, 96, 152),
    (256, 112, 160),
    (160, 64, 128),
    (224, 64, 168),
    (320, 128, 180),
]


@lru_cache(maxsize=101)
def bank(i):
    rows = [sign.RAW[j] for j in PHASES[str(i)]]
    if 66 <= i:
        rows += EXTRA
    return pilot.extra_bank(list(dict.fromkeys(rows)))


def check(job):
    i, j = job
    sign.A = RADIUS
    sign.bank_for = bank
    stream = io.StringIO()
    with contextlib.redirect_stdout(stream):
        sign.piece(i, j, 4)
    levels = [
        tuple(map(int, m.groups()))
        for m in re.finditer(
            r"level (\d+), (\d+) boxes, (\d+) unresolved", stream.getvalue()
        )
    ]
    assert (
        levels
        and levels[-1][2] == 0
        and [lv for lv, _, _ in levels] == list(range(len(levels)))
    )
    return i, j, sum(n for _, n, _ in levels), levels[-1][0]


def pieces():
    lines = Path(__file__).with_name("242-odd-replay.tsv").read_text().splitlines()[1:]
    counts = {int(k[0]): int(k[2]) for line in lines if (k := line.split())}
    assert set(counts) == set(range(101))
    panels = sorted(counts, key=counts.get, reverse=True)
    return [(i, j) for i in panels for j in range(4)]


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--workers", type=int, default=1)
    arg.add_argument("--piece", nargs=2, type=int, metavar=("PANEL", "QUARTER"))
    opts = arg.parse_args()
    jobs = pieces() if opts.piece is None else [tuple(opts.piece)]
    assert opts.workers >= 1 and all(0 <= i < 101 and 0 <= j < 4 for i, j in jobs)
    report = []
    print("panel\tquarter\tpolar_boxes\tmax_depth", flush=True)
    with ProcessPoolExecutor(opts.workers) as pool:
        futures = {pool.submit(check, job): job for job in jobs}
        for future in as_completed(futures):
            result = future.result()
            report.append(result)
            print(*result, sep="\t", flush=True)
    assert sorted((i, j) for i, j, _, _ in report) == sorted(jobs)
    print(
        f"Verified {len(report)} signed subpanels at radius {RADIUS} with {sum(n for _, _, n, _ in report)} polar boxes through depth {max(d for *_, d in report)}.",
        flush=True,
    )
