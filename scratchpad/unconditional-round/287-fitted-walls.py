"""Check supporting contacts of the 2.29 fitted comparison inside W."""

import argparse
import csv
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

directory = Path(__file__).resolve().parent
sys.path.insert(0, str(directory))
curve = import_module("287-fitted-curve")
previous = import_module("285-fitted-walls")
ROWS = json.loads((directory / "287-fitted-rows.json").read_text())


def verify(piece, method="auto"):
    wall = curve.wall
    original_run = wall.rear.run
    wall.guard.configure()
    cuts = curve.cuts()

    def checked_run(i, part, parts, widen):
        assert (i, part, parts) == piece
        assert wall.rear.A == curve.RADIUS and wall.rear.OFFSET == 0
        assert widen == F(69, 64) and wall.rear.pair.spline.graph is curve.graph
        assert tuple(wall.guard.graph_region()[i : i + 2]) == tuple(cuts[i : i + 2])
        return original_run(i, part, parts, widen=widen)

    with patch.object(wall.rear, "run", checked_run):
        return run_with_bank(piece, method)


def run_with_bank(piece, method):
    i = piece[0]
    assert method in ("auto", "previous", "fitted")
    if method == "previous" or (method == "auto" and str(i) not in ROWS):
        with patch.object(previous, "curve", curve):
            return previous.verify(piece)
    wall = curve.wall
    contact = previous.contact
    pars = [[v / 8 for v in q] for q in ROWS[str(i)]]
    evaluate = contact.left.original_check
    charts = wall.rear.front.projective
    project = charts.projective

    def choose(cell, ratios):
        return evaluate(
            cell, ratios=(0.03125, 0.004, 0.00012, 0.125, 2**-13, 0.000005, 1e-9)
        )

    def deeper(mats, depth):
        return project(mats, depth=max(depth, 10))

    with (
        patch.multiple(
            wall, RADIUS=curve.RADIUS, graph=curve.graph, shifted_cuts=curve.cuts
        ),
        patch.dict(wall.BANK, {str(i): pars}),
        patch.object(wall.forward, "adaptive_cell", contact.check_trained),
        patch.object(contact.left, "original_check", choose),
        patch.object(charts, "projective", deeper),
    ):
        return wall.verify(piece)


def manifest():
    cuts = curve.cuts()
    rows = []
    with (directory / "287-fitted-replay.tsv").open() as stream:
        for entry in csv.DictReader(stream, delimiter="\t"):
            i, j, parts = (int(entry[k]) for k in ("panel", "part", "parts"))
            assert 0 <= i < 105 and 0 <= j < parts
            l, r = cuts[i : i + 2]
            x, z = [l + (r - l) * t / parts for t in (j, j + 1)]
            assert (x, z) == (F(entry["x_lower"]), F(entry["x_upper"]))
            floor = min(curve.graph(v)[0] for v in (x, z))
            top = (
                min(
                    max((curve.wall.WIDE * c - u * v) / w for v in (x, z))
                    for u, w, c in curve.wall.guard.ORIGINAL_ROWS()
                    if w > 0
                )
                - floor
            )
            assert F(entry["max_offset"]) == F((1024 * top).__ceil__(), 1024)
            method = entry["method"]
            assert method in ("previous", "fitted")
            assert method == "previous" or str(i) in ROWS
            totals = tuple(
                int(entry[k]) for k in ("spatial", "curvature", "projective")
            )
            assert all(v > 0 for v in totals)
            rows.append(((i, j, parts), method, x, z, totals))
    assert {record[0][0] for record in rows} == set(range(105))
    assert rows[0][2] == cuts[0] and rows[-1][3] == cuts[-1]
    assert all(a[3] == b[2] for a, b in pairwise(rows))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels", nargs="+", type=int, default=range(105))
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--parts", type=int)
    parser.add_argument("--audit", action="store_true")
    options = parser.parse_args()
    expected = {}
    curve.facets()
    if (
        options.audit
        or options.parts is None
        and (directory / "287-fitted-replay.tsv").exists()
    ):
        replay = manifest()
        if options.audit:
            totals = [sum(row[4][j] for row in replay) for j in range(3)]
            print(f"{len(replay)} pieces cover 105 panels; accepted counts {totals}.")
            sys.exit(0)
        tasks = [(r[0], r[1]) for r in replay if r[0][0] in options.panels]
        expected = {r[0]: (r[2], r[3], r[4]) for r in replay}
    else:
        parts = options.parts or 1
        tasks = [((i, j, parts), "auto") for i in options.panels for j in range(parts)]
    assert tasks
    failures = 0
    with ProcessPoolExecutor(options.jobs) as pool:
        futures = {pool.submit(verify, piece, method): piece for piece, method in tasks}
        for f in as_completed(futures):
            try:
                result = f.result()
                if expected:
                    piece = futures[f]
                    xl, xr, counts = expected[piece]
                    assert result[:3] == piece and result[3:5] == (xl, xr)
                    assert result[6:] == counts, (piece, result[6:], counts)
                print(*result, sep="\t", flush=True)
            except RuntimeError as exc:
                print("Unresolved", *futures[f], exc, sep="\t", flush=True)
                failures += 1
    if failures:
        sys.exit(f"{failures} unresolved pieces")
