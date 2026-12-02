"""Check the axial support inequalities at the 2.27 native reporting radius."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
axial = import_module("255-axial-caps")
RADIUS = F(227, 100)
EXTRA = {-1: F(0), 1: F(1, 8)}
original_builder = axial.make_bank.__wrapped__


@cache
def expanded_bank(side, band):
    with patch.object(axial, "A", RADIUS):
        rows, engine, base = original_builder(side, band)
    source = Path(__file__).with_name("264-rows.json")
    more = json.loads(source.read_text()).get(f"{side} {band}", [])
    additional = [tuple(z) for z in more if tuple(z) not in rows]
    return (
        (*rows, *additional),
        engine,
        axial.project.paired.lib.augment(RADIUS, base, additional),
    )


def pieces():
    for side, band, stripe, cell in axial.regions():
        left, right, bottom, top = cell
        left = max(left, axial.SIDE_CAP[side] + EXTRA[side])
        if left < right and not axial.outside(side, (left, right, bottom, top)):
            yield side, band, stripe, (left, right, bottom, top)


def verify(task):
    with patch.multiple(axial, A=RADIUS, make_bank=expanded_bank):
        return axial.run(task)


def spectrum():
    previous = axial.wide.physical.previous
    previous.configure(RADIUS, True, "237-weights.json")
    rows = previous.roof.expanded_rows()
    for side, pos in ((-1, 0), (1, 14)):
        u, v, c = rows[pos]
        assert u == side and v == 0 and c == axial.SIDE_CAP[side]
        rows[pos] = (u, v, c + EXTRA[side])
    for k in range(-20, 25):
        x = F(k, 4)
        y, slope, _ = previous.curve(x, previous.RIGHT)
        row = (-slope, F(1), y - slope * x)
        if row not in rows:
            rows.append(row)
    counts, cells = previous.roof.poly.spectrum.count(rows, F(1, 24))
    print(f"Tangent comparison with enlarged caps: {counts}, {cells} upper cells.")
    assert counts == [2, 0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--piece", nargs="+", type=int)
    parser.add_argument("--spectrum", action="store_true")
    args = parser.parse_args()
    if args.spectrum:
        spectrum()
        sys.exit(0)
    tasks = list(pieces())
    if args.piece:
        prefix = tuple(args.piece)
        tasks = [t for t in tasks if t[: len(prefix)] == prefix]
        if not tasks:
            parser.error("empty axial selector")
    tasks.sort(key=lambda t: (t[1], t[2], t[0]))
    failed = []
    with ProcessPoolExecutor(args.jobs) as pool:
        work = {pool.submit(verify, t): t[:3] for t in tasks}
        for future in as_completed(work):
            try:
                print(*future.result(), sep="\t", flush=True)
            except RuntimeError as error:
                failed.append(work[future])
                print(error, file=sys.stderr, flush=True)
    if failed:
        sys.exit(f"Unresolved axial regions: {failed}")
