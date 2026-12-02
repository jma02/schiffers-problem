"""Exclude wall contacts on the 457/200 rational comparison."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
curve = import_module("285-fitted-curve")
wall = curve.wall
contact = import_module("274-left-center")
BANK = json.loads((here / "285-fitted-rows.json").read_text())


def verify(piece):
    i = piece[0]
    if i < 17:
        with (
            patch.object(wall, "graph", curve.graph),
            patch.object(contact, "RADIUS", curve.RADIUS),
        ):
            return contact.verify(piece)
    rows = [[v / 8 for v in row] for row in BANK[str(i)]]
    with (
        patch.multiple(
            wall, RADIUS=curve.RADIUS, graph=curve.graph, shifted_cuts=curve.cuts
        ),
        patch.dict(wall.BANK, {str(i): rows}),
        patch.object(wall.forward, "adaptive_cell", contact.check_trained),
    ):
        return wall.verify(piece)


def jobs(panels):
    for i in panels:
        n = 4 if i in (21, 53, 87, 90, 91, 96, 99, 101, 103, 104) else 1
        for j in range(n):
            yield i, j, n


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panels", type=int, nargs="+", default=range(105))
    p.add_argument("--jobs", type=int, default=1)
    args = p.parse_args()
    curve.facets()
    failed = 0
    with ProcessPoolExecutor(args.jobs) as pool:
        futures = {pool.submit(verify, t): t for t in jobs(args.panels)}
        for f in as_completed(futures):
            try:
                print(*f.result(), sep="\t", flush=True)
            except RuntimeError as exc:
                print("Unresolved", *futures[f], exc, sep="\t", flush=True)
                failed += 1
    if failed:
        sys.exit(f"{failed} unresolved pieces")
