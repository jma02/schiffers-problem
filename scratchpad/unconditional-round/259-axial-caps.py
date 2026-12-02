"""Certify the original axial slab at native kR=2.25 using the three-mode guard."""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
axial = import_module("255-axial-caps")
RADIUS = F(9, 4)
original_bank_builder = axial.make_bank.__wrapped__


@cache
def bank(side, band):
    # The 255 cache is indexed by side and band at its own fixed radius.
    with patch.object(axial, "A", RADIUS):
        return original_bank_builder(side, band)


def verify(task):
    with patch.multiple(axial, A=RADIUS, make_bank=bank):
        return axial.run(task)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--piece", nargs="+", type=int)
    args = parser.parse_args()
    tasks = list(axial.regions())
    assert len(tasks) == 114
    if args.piece:
        prefix = tuple(args.piece)
        tasks = [t for t in tasks if t[: len(prefix)] == prefix]
        if not tasks:
            parser.error("no matching axial region")
    # Start both sides and the forward axis early.
    tasks.sort(key=lambda t: (t[1], t[2], t[0]))
    failed = []
    with ProcessPoolExecutor(args.jobs) as pool:
        work = {pool.submit(verify, task): task for task in tasks}
        for future in as_completed(work):
            try:
                print(*future.result(), sep="\t", flush=True)
            except RuntimeError as error:
                failed.append(work[future][:3])
                print(error, file=sys.stderr, flush=True)
    if failed:
        sys.exit(f"Unresolved axial regions: {failed}")
