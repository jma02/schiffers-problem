"""Verify zero-offset contacts on the left and center of the shifted roof at 2.27."""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
left = import_module("268-shifted-left")
shifted = left.shifted
central = json.loads((directory / "265-central-rows.json").read_text())
trained = json.loads((directory / "274-trained-rows.json").read_text())
RADIUS = F(227, 100)
PANELS = (*range(19), *range(23, 62))


def check_trained(cell, ratios):
    l, r, offset, _ = cell
    yl, yr = (shifted.graph(x)[0] for x in (l, r))
    # A concave upper facet projection attains its minimum at an endpoint.
    for u, v, c in shifted.guard.ORIGINAL_ROWS():
        if v > 0 and min(u * l + v * yl, u * r + v * yr) + v * offset > shifted.WIDE * c:
            return 0, 0
    return left.original_check(cell, ratios=(0.03125, 0.125, 0.004, 2**-13))


def verify(piece):
    i = piece[0]
    assert i in PANELS
    if str(i) in trained:
        bank = [[v / 8 for v in row] for row in trained[str(i)]]
        with (
            patch.dict(shifted.BANK, {str(i): bank}),
            patch.object(shifted, "RADIUS", RADIUS),
            patch.object(shifted.forward, "adaptive_cell", check_trained),
        ):
            return shifted.verify(piece)
    if i < 33:
        with patch.object(shifted, "RADIUS", RADIUS):
            return left.verify(piece)
    with (
        patch.object(shifted, "RADIUS", RADIUS),
        patch.dict(shifted.BANK, {str(i): central[str(i)]}),
    ):
        return shifted.verify(piece)


def jobs(panels=PANELS):
    for i in panels:
        assert i in PANELS
        parts = 4 if i == 23 else 1
        for j in range(parts):
            yield i, j, parts


def audit():
    shifted.guard.configure()
    cuts = shifted.shifted_cuts()
    assert (cuts[0], cuts[19], cuts[23], cuts[62]) == (
        F(-37635, 8192), F(-21, 8), F(-9, 4), F(3, 2),
    )
    with (directory / "274-left-center.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    seen = []
    totals = [0, 0, 0]
    for row in rows:
        i, j, n = (int(row[k]) for k in ("panel", "part", "parts"))
        seen.append((i, j, n))
        l, r = cuts[i : i + 2]
        xl, xr = (l + (r - l) * t / n for t in (j, j + 1))
        assert (F(row["x_lower"]), F(row["x_upper"])) == (xl, xr)
        y = min(shifted.graph(x)[0] for x in (xl, xr))
        upper = min(
            max((shifted.WIDE * c - u * x) / v for x in (xl, xr))
            for u, v, c in shifted.guard.ORIGINAL_ROWS() if v > 0
        ) - y
        assert F(row["max_offset"]) == F((upper * 1024).__ceil__(), 1024)
        for k, key in enumerate(("spatial_cells", "curvature_cells", "projective_nodes")):
            work = int(row[key])
            assert work > 0
            totals[k] += work
    assert seen == list(jobs())
    print(f"{len(rows)} pieces cover {len(PANELS)} panels. Replay totals: {totals}.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panels", type=int, nargs="+", default=PANELS)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--audit", action="store_true")
    args = p.parse_args()
    if args.audit:
        audit()
        sys.exit()
    pieces = list(jobs(args.panels))
    with ProcessPoolExecutor(args.jobs) as pool:
        tasks = {pool.submit(verify, piece): piece for piece in pieces}
        failed = 0
        for future in as_completed(tasks):
            try:
                print(*future.result(), sep="\t", flush=True)
            except RuntimeError as exc:
                print("Unresolved", *tasks[future], exc, sep="\t", flush=True)
                failed += 1
    if failed:
        sys.exit(f"{failed} unresolved pieces")
