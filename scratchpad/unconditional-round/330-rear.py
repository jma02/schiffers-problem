"""Replay the rear axial patch at native radius 2.301 with finer Bernstein bounds."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from importlib import import_module
from pathlib import Path
import sys
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
native = import_module("305-axial-caps")
radius = F(2301, 1000)
key = (-1, 2, -1)
parent = (F(37635, 8192), F(37891, 8192), F(1, 4), F(3, 8))
terminal = (F(37635, 8192), F(37643, 8192), F(273, 1024), F(274, 1024))
expected = (
    (19, 0, 342, 112375, 6), (16, 0, 271, 82916, 5),
    (4, 0, 56, 12542, 2), (4, 0, 56, 12466, 2),
    (13, 0, 216, 65381, 5), (12, 0, 189, 54132, 4),
    (4, 0, 54, 10758, 2), (4, 0, 52, 9886, 2),
    (11, 0, 169, 45649, 4), (10, 0, 150, 40021, 4),
    (4, 0, 52, 9644, 2), (4, 0, 50, 7930, 2),
    (8, 0, 126, 36062, 4), (7, 0, 111, 31119, 4),
    (4, 0, 49, 7784, 2), (4, 0, 48, 7254, 2),
)


def replay(box, bound):
    projective = native.project.projective
    original = projective.projective

    def refined(matrices, depth=7):
        assert depth == 7
        return original(matrices, depth=bound)

    with patch.object(projective, "projective", refined):
        return native.verify(radius, (*key, box))[-5:]


def replay_tile(index):
    box = parent
    for digit in f"{index:04b}":
        box = native.project.split(box)[int(digit)]
    result = replay(box, 9)
    assert result == expected[index], (index, result, expected[index])
    return index, result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--terminal", action="store_true")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--tile", type=int, choices=range(16))
    args = parser.parse_args()
    assert [t[3] for t in native.regions() if t[:3] == key] == [parent]
    assert args.jobs > 0
    if args.terminal:
        observed = replay(terminal, 8)
        assert observed == (1, 0, 18, 5375, 0), observed
        print("Terminal", observed, flush=True)
    else:
        indices = [args.tile] if args.tile is not None else range(16)
        with ProcessPoolExecutor(min(len(indices), args.jobs)) as pool:
            futures = [pool.submit(replay_tile, i) for i in indices]
            for future in as_completed(futures):
                print("Tile", *future.result(), flush=True)
        print("Verified", len(indices), "rear tiles.", flush=True)
