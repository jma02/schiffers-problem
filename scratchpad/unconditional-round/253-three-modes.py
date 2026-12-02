"""Enclose every matching obstacle in a three-mode polygon through kR=2.25."""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
physical = import_module("245-translated-enclosure")


def configure():
    physical.RADIUS = F(9, 4)
    physical.WIDEN = F(69, 64)
    physical.configure()


def check(piece):
    configure()
    _, boxes, depth, error = physical.verify(piece)
    if error:
        raise ValueError(f"{piece}: {error}")
    return boxes, depth


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--spectrum", action="store_true")
    args = parser.parse_args()
    configure()
    if args.spectrum:
        counts, cells = physical.roof.poly.spectrum.count(physical.wider_rows(), F(1, 12))
        assert (counts, cells) == ([2, 1], 5243)
        print(f"At most {counts[0]} even modes and {counts[1]} odd mode on {cells} upper cells.")
    else:
        tasks = [p for p in physical.pieces() if p[0] == "wide"]
        assert len(tasks) == 164
        with ProcessPoolExecutor(args.jobs) as pool:
            for p, (boxes, depth) in zip(tasks, pool.map(check, tasks), strict=True):
                print(" ".join(map(str, p)), boxes, depth, sep="\t", flush=True)
