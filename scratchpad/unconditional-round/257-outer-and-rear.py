"""Replay the preliminary polygon and unsigned left/central graph at kR=2.235."""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
physical = import_module("245-translated-enclosure")
RADIUS = F(447, 200)


def pieces(stage):
    if stage == "wide":
        yield from (p for p in physical.pieces() if p[0] == "wide")
    else:
        for i in range(17 if stage == "graph" else 60):
            if stage == "fringe" and i == 20:
                continue  # 254 checks this entire panel out to (69/64)Q.
            for j in range(physical.parts(i)):
                yield stage, i, j


def verify(piece):
    physical.RADIUS = RADIUS
    physical.configure()
    assert physical.engine.A == RADIUS
    return physical.verify(piece)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("wide", "graph", "fringe"))
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--panel", type=int)
    args = parser.parse_args()
    physical.RADIUS = RADIUS
    physical.configure()
    tasks = [p for p in pieces(args.stage) if args.panel is None or p[1] == args.panel]
    assert tasks
    with ProcessPoolExecutor(args.jobs) as pool:
        futures = [pool.submit(verify, p) for p in tasks]
        bad = 0
        for future in as_completed(futures):
            p, boxes, depth, message = future.result()
            print(" ".join(map(str, p)), boxes, depth, message, sep="\t", flush=True)
            bad += bool(message)
    if bad:
        sys.exit(f"{bad} unfinished pieces")
