"""Unsigned exclusion over the five final rear cells of the 2.23 lifted roof."""

import contextlib
import io
import re
import sys
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
guard = import_module("245-translated-enclosure")

# Each triple is (32 lambda, 256 eta, 16 k), with phase pi*k/16.
ROWS = (
    (201, 110, 113),
    (200, 108, 112),
    (198, 107, 111),
    (197, 106, 110),
    (196, 104, 109),
    (196, 103, 108),
    (195, 100, 106),
    (196, 97, 104),
    (202, 92, 100),
    (204, 110, 113),
    (202, 107, 111),
    (201, 104, 109),
    (199, 100, 106),
    (211, 110, 114),
    (208, 108, 112),
    (206, 105, 110),
    (204, 100, 106),
    (256, 92, 112),
    (320, 102, 128),
    (512, 128, 144),
    (896, 164, 154),
    (1536, 166, 176),
    (2048, 179, 208),
    (3200, 189, 224),
    (4096, 195, 238),
)


def run(j):
    assert 27 <= j <= 31
    guard.configure()
    cuts = guard.graph_region()
    i = 20
    lo, hi = cuts[i : i + 2]
    cuts[i : i + 2] = [lo + (hi - lo) * h / 32 for h in (j, j + 1)]
    engine = guard.engine
    engine.CUTS = cuts
    engine.panel.cache_clear()

    @cache
    def rows(i):
        orig = guard.roof.lib.BASE_BANK(guard.RADIUS, 0, 1)
        return guard.roof.lib.augment(guard.RADIUS, tuple(z[:0] for z in orig), ROWS)

    assert engine.A == guard.RADIUS == F(223, 100)
    assert guard.roof.jet.w.wall.ORDER == 24 and engine.graph is guard.lifted_graph
    engine.rows_for = rows
    assert (lo, hi) == (F(-51, 20), F(-5, 2))
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        engine.certify_panel(i)
    levels = re.findall(r"level (\d+), (\d+) boxes, (\d+) unresolved", out.getvalue())
    assert levels and int(levels[-1][-1]) == 0
    return (
        j,
        tuple(cuts[i : i + 2]),
        sum(int(count) for _, count, _ in levels),
        int(levels[-1][0]),
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--piece", type=int)
    p.add_argument("--workers", type=int, default=3)
    args = p.parse_args()
    todo = list(range(27, 32)) if args.piece is None else [args.piece]
    with ProcessPoolExecutor(args.workers) as pool:
        for result in pool.map(run, todo):
            print("Certified", result, flush=True)
